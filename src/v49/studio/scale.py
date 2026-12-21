"""Recover GNM model millimetres from matching packed geometry, not from a photograph.

Read the official marker declarations as data without importing the fitter.
The study has no known physical scale for the actual person.
"""
import argparse
import ast
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def markers(path):
    keys = {"SCLERA_SIDE_INDICES", "CORNEAL_APEX_INDEX", "LIMBUS_POINT_INDEX"}
    result = {}
    for node in ast.parse(path.read_text(encoding="utf-8-sig")).body:
        if isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            name = node.target.id
            if name in keys:
                result[name] = ast.literal_eval(node.value)
    check(result.keys() == keys, "Missing official GNM eye marker declarations")
    return {name: [*result["SCLERA_SIDE_INDICES"][name],
                   result["CORNEAL_APEX_INDEX"][name], result["LIMBUS_POINT_INDEX"][name]]
            for name in ("left", "right")}


def recover(args):
    with np.load(args.head) as h, np.load(args.model) as model:
        native = h["V"]
        rebuilt = (model["template_vertex_positions"]
                   + np.einsum("i,ijk->jk", h["I"], model["vertex_identity_basis"])
                   + np.einsum("i,ijk->jk", h["E"], model["expression_basis"]))
        masks = dict(zip(model["vertex_group_names"], model["vertex_groups"] > .5))
    check(np.array_equal(rebuilt, native), "Native expression or identity mismatch")
    centers = [native[masks["pupils"] & masks[k + "_eye"]].mean(0)
               for k in ("left", "right")]
    width = float(centers[0][0] - centers[1][0])
    check(width > 0, "Unexpected horizontal eye orientation")
    normalized = (native - (centers[0] + centers[1]) * .5) / width * 90.
    sel = np.load(args.sel)
    check(sel.ndim == 1 and np.issubdtype(sel.dtype, np.integer)
          and np.all(np.diff(sel.astype(np.int64)) > 0)
          and sel[0] >= 0 and sel[-1] < len(native), "Invalid packed index map")
    expected = normalized[sel].astype("<f4")
    groups = {k: a[sel] for k, a in masks.items()}
    eyes = groups["eyes"]
    specs = markers(args.collision)
    metadata = {
        "model_mm_per_u": width * 1000. / 90.,
        "native_horizontal_pupil_spacing_m": width,
        "normalized_pupil_spacing_u": 90.,
        "physical_person_scale_verified": False,
        "scope": "GNM model dimensions only. No photo-based absolute scale.",
        "axes": "X character left, Y up, Z forward. Coordinates relative to nose tip.",
        "methods": {
            "placement": "Robust ocular shell fit. Protrusion is apex Z minus center Z minus radius.",
            "gnm": "Center is the official sclera pair midpoint. Radius is half their distance. Bulge is apex distance minus radius.",
            "thickness": "Fixed outer material vertex normal to first valid lining hit. Missing hits are empty.",
            "wrap": "True section through the robust fitted center. Source tolerance is in packed units.",
            "landmarks": "Signed center minus landmark and apex minus landmark offsets."
        },
        "native_reconstruction_exact": True,
        "marker_order": ["sclera_0", "sclera_1", "corneal_apex", "limbus"],
        "markers": {}, "versions": {},
        "source_sha256": {k: digest(getattr(args, k)) for k in ("model", "head", "sel", "collision")}
    }
    for name, ids in specs.items():
        packed = np.searchsorted(sel, ids)
        check(np.array_equal(sel[packed], ids), "Unmapped official eye landmark")
        check(np.all((groups[name + "_eye"] & groups["eye_exteriors"])[packed]),
              "Incorrect eye landmark membership")
        metadata["markers"][name] = {"native": ids, "packed": packed.tolist()}

    reference = None
    frames = {}
    for version, app in [("V14.46", args.app46), ("V14.48", args.app48)]:
        raw = (app / "YA14.bin").read_bytes()
        n, m, channels, marks = map(int, np.frombuffer(raw, "<i4", 4))
        offset = 16 + 4 * (4 * m + marks + n + 12)
        check(len(sel) == n and len(raw) == offset + (channels + 1) * n * 12, "Pack layout mismatch")
        base = np.frombuffer(raw, "<f4", 3 * n, offset).reshape(n, 3)
        # Recreate the cropped neck boundary independently from the packed quad topology.
        q = np.frombuffer(raw, "<i4", 4 * m, 16).reshape(m, 4)
        edges = np.stack([q, np.roll(q, 1, axis=1)], axis=2).reshape(-1, 2)
        unique, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
        rim = np.unique(unique[counts == 1])
        rim = rim[expected[rim, 1] < -165.]
        restored = expected.copy()
        restored[rim, 1] = -181.
        check(restored.tobytes() == base.tobytes(), "Base pack fails exact recovery")
        series = np.memmap(app / "dense.raw", dtype="<f4", mode="r").reshape(3, 101, n, 3)[0]
        if reference is None:
            reference = series[0, eyes].copy()
        check(np.all(series[:, eyes] == reference), "Eye geometry changed across neutral blink samples")
        frames[version] = series[0].astype(float)
        metadata["versions"][version] = {
            "pack_sha256": hashlib.sha256(raw).hexdigest(),
            "dense_sha256": digest(app / "dense.raw"),
            "pack_bit_exact_after_neck_trim": True, "vertices": n,
            "trimmed_neck_vertices": int(len(rim)), "ocular_vertices": int(eyes.sum()),
            "fixed_eyes_neutral_blink_samples": len(series), "eye_checks": {}
        }
    return metadata, groups, frames


def convert(args, meta, groups, frames):
    factor = meta["model_mm_per_u"]
    rows = []

    def load(name):
        path = args.sections / (name + ".csv")
        meta["source_sha256"][name] = digest(path)
        with path.open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.DictReader(stream))

    tables = {name: load(name) for name in ("placement", "landmarks", "thickness", "wrap")}
    for version, v in frames.items():
        nose = v[v[:, 2].argmax()]
        for side, name in (("L", "left"), ("R", "right")):
            def read(table, key, expected_keys):
                subset = [r for r in tables[table] if r.get("build", r.get("version")) == version
                          and r["side"] == side]
                check(all(r.get("unit", "u") == "u" for r in subset), "Expected packed units")
                result = {r.get(key): r for r in subset}
                check(len(subset) == len(result) and result.keys() == set(expected_keys),
                      f"Missing or duplicate {table} measurements for {version} {side}")
                return result

            def add(source, quantity, value, landmark="", blink=""):
                if value != "":
                    value = float(value)
                    check(np.isfinite(value), "Invalid value for " + quantity)
                rows.append([version, side, blink, source, landmark, quantity, value,
                             "" if value == "" else value * factor])

            land = read("landmarks", "landmark", "BNMAT")
            fit = read("placement", None, [None])[None]
            c = np.array([float(land["A"]["c" + k]) for k in "xyz"])
            radius = float(fit["radius"])
            indices = meta["markers"][name]["packed"]
            shell = groups[name + "_eye"] & groups["eye_exteriors"]
            check(shell.sum() == int(fit["count"]), "Ocular group differs from measurement")
            check(np.flatnonzero(shell)[v[shell, 2].argmax()] == indices[2],
                  "Eye frontmost point differs from official corneal apex")
            s0, s1, apex, limbus = v[indices] - nose
            center = (s0 + s1) / 2.
            r = np.linalg.norm(s0 - s1) / 2.
            bulge = np.linalg.norm(apex - center) - r
            err = np.abs(np.linalg.norm(v[shell] - nose - c, axis=1) - radius)
            np.testing.assert_allclose(np.percentile(err, [50, 95]),
                                       [float(fit[k]) for k in ("median_abs", "p95_abs")], atol=1e-6)
            np.testing.assert_allclose(apex[2] - c[2] - radius, float(fit["protrusion"]), atol=1e-6)
            meta["versions"][version]["eye_checks"][side] = {
                "anterior_max_is_official_apex": True,
                "gnm_radius_mm": float(r * factor), "gnm_bulge_mm": float(bulge * factor),
                "gnm_minus_robust_center_mm": ((center - c) * factor).tolist(),
                "robust_radius_mm": radius * factor,
                "robust_axial_protrusion_mm": float(fit["protrusion"]) * factor
            }
            for k in ("radius", "protrusion", "median_abs", "p95_abs", "rear_fit_radius",
                      "rear_minus_center_x", "rear_minus_center_y", "rear_minus_center_z"):
                add("placement", k, fit[k])
            add("gnm", "radius", r)
            add("gnm", "bulge", bulge)
            for j, axis in enumerate("xyz"):
                add("placement", "center_" + axis, c[j])
                add("gnm", "center_" + axis, center[j])
                add("gnm", "limbus_" + axis, limbus[j])
            for tag, row in land.items():
                p = np.array([float(row[k]) for k in "xyz"])
                np.testing.assert_allclose([*c, radius], [float(row[k]) for k in ("cx","cy","cz","R")])
                np.testing.assert_allclose((c - p)[[2, 1]], [float(row[k]) for k in ("center_front", "center_up")])
                if tag == "A":
                    np.testing.assert_allclose(p, apex, atol=1e-6)
                for j, axis in enumerate("xyz"):
                    add("landmarks", axis, p[j], tag)
                for j, direction in [(2, "front"), (1, "up")]:
                    add("landmarks", "center_" + direction, c[j] - p[j], tag)
                    add("landmarks", "apex_" + direction, apex[j] - p[j], tag)
            for phase, row in read("thickness", "phase_index", ["0","1","2"]).items():
                for k in ("upper", "lower"):
                    add("thickness", k, row[k], blink=50 * int(phase))
            for blink, row in read("wrap", "blink", ["0","50","100"]).items():
                for k in ("upper_gap", "lower_gap", "minimum_separation", "band_separation",
                          "band_width", "eye_pen", "lid_pen"):
                    add("wrap", k, row[k], blink=blink)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("model", "head", "sel", "collision", "app46", "app48", "sections", "csv", "report"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    check(not args.csv.exists() and not args.report.exists() and args.csv.resolve() != args.report.resolve(),
          "Choose two fresh output paths")
    meta, groups, frames = recover(args)
    rows = convert(args, meta, groups, frames)
    body = json.dumps(meta, indent=2, allow_nan=False)
    with args.csv.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow("version side blink source landmark quantity u model_mm".split())
        writer.writerows(rows)
    with args.report.open("x", encoding="utf-8") as f:
        f.write(body + "\n")
    print("Model mm per packed unit", meta["model_mm_per_u"], "rows", len(rows))


if __name__ == "__main__":
    main()
