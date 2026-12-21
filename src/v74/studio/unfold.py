"""Unfold isolated twisted quads of a registered static head.

Usage: python -B unfold.py INPUT.npz NEW.npz
Then run the Blender collision audit in v73 on both files. Local shape
constraints alone do not detect non-neighbouring surface intersections.
Distances use the input's model millimetres.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


def dot(a, b):
    return (a * b).sum(axis=-1)


def corner(v):
    # Ordered normals at the four corners. Pairs 1,3 and 0,2 give both
    # triangulations of each quad, with consistent winding.
    return np.cross(np.roll(v, -1, axis=1) - v, np.roll(v, 1, axis=1) - v)


def unit(n):
    return n / np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1e-20)


def cosines(n):
    u = unit(n)
    return np.column_stack((dot(u, unit(n.sum(1, keepdims=True))),
                            dot(u[:, 1], u[:, 3]), dot(u[:, 0], u[:, 2])))


def scan(p, q):
    # Match the legacy corner and 0-2 diagonal test. Also inspect the
    # alternative diagonal since editors may triangulate either way.
    scores = cosines(corner(p[q]))
    bad = (scores[:, :5] <= 0).any(1)
    extra = scores[:, 5] <= 0
    if not np.isfinite(scores).all():
        raise ValueError("Invalid normals")
    return dict(quads=len(q), folded=np.flatnonzero(bad).tolist(),
                alternate_only=np.flatnonzero(extra & ~bad).tolist(),
                min_corner=float(scores[:, :4].min()),
                min_diagonal=scores[:, 4:].min(0).tolist())


def patches(q, defects, pinned):
    # Merge one-ring supports if either solve could affect the same quad.
    # A large coupled problem is outside the scope of this local repair.
    components = []
    for face in sorted(defects):
        touching = np.isin(q, q[face]).any(1)
        free = set(q[touching].ravel()) - pinned
        if not free:
            raise ValueError("All vertices in repair patch are locked")
        affected = set(np.flatnonzero(np.isin(q, list(free)).any(1)))
        for group, faces in components.copy():
            if affected & faces:
                components.remove((group, faces))
                free |= group
                affected |= faces
        components.append((free, affected))
    for free, faces in components:
        if len(free) > 64:
            raise ValueError("Too many coupled vertices for a local repair")
        yield np.array(sorted(free)), np.array(sorted(faces))


def repair_patch(points, quads, free):
    # Parameterize in hundredths of a model mm to keep SLSQP's finite
    # differences well conditioned. Fixed vertices map to the zero row.
    origin = points[quads]
    rows = np.zeros(len(points), dtype=int)
    rows[free] = np.arange(1, len(free) + 1)
    idx = rows[quads]
    initial = corner(origin)
    normals = unit(initial)
    area = np.linalg.norm(initial, axis=-1)
    if area.min() < 1e-12:
        raise ValueError("Degenerate input triangle requires separate review")

    def slack(d):
        delta = np.vstack(([0., 0., 0.], d.reshape(-1, 3) * .01))
        n = corner(origin + delta[idx])
        # Both diagonal choices must unfold. Retain triangle orientation
        # and at least 60% of each triangle's original area.
        return np.concatenate(((cosines(n) - .30).ravel(),
                               (dot(unit(n), normals) - .65).ravel(),
                               (np.linalg.norm(n, axis=2) / area - .60).ravel()))

    result = minimize(lambda d: d @ d, np.zeros(len(free) * 3),
                      method="SLSQP", jac=lambda d: 2 * d,
                      constraints={"type": "ineq", "fun": slack},
                      options={"maxiter": 100, "ftol": 1e-9})
    if not result.success or not np.isfinite(result.x).all() or slack(result.x).min() < -1e-7:
        raise ValueError("No safe patch solution: " + result.message)
    d = result.x.reshape(-1, 3) * .01
    length = np.linalg.norm(d, axis=1)
    if length.max() > .025:
        raise ValueError("Repair exceeds the local displacement budget")
    changed = length > 1e-7
    points[free[changed]] += d[changed]
    final = corner(points[quads])
    quality = dict(min_cosine=float(cosines(final).min()),
                   min_area_ratio=float((np.linalg.norm(final, axis=2) / area).min()),
                   min_normal_agreement=float(dot(unit(final), normals).min()))
    if min(quality[k] - limit for k, limit in zip(quality, (.30, .60, .65))) < -1e-4:
        raise ValueError("Repair lost its margins after rounding")
    return dict(moved=free[changed].tolist(), patch_faces=len(idx),
                max_mm=float(length.max()), **quality)


def unfold(data):
    q = data["q"]
    original = data["world_mm"]
    mm = float(data["mm"])
    if not np.isfinite(original).all() or not 0 < mm < np.inf or not np.allclose(
            original, (data["fit"] - data["origin"]) * mm + data["tip"], atol=2e-6, rtol=0):
        raise ValueError("Invalid registered coordinates")
    locked = np.unique(np.concatenate([data[k].ravel() for k in ("extra", "contact", "rim_ids")]))
    before = scan(original, q)
    defects = before["folded"] + before["alternate_only"]
    if len(defects) > 32:
        raise ValueError("Widespread defects require a different approach")
    p = original.copy()
    reports = [repair_patch(p, q[faces], free)
               for free, faces in patches(q, defects, set(locked))]
    if not np.array_equal(p[locked], original[locked]):
        raise ValueError("Locked vertex moved")
    after = scan(p, q)
    # Blender static head positions are stored as float32 metres.
    rounded = scan((p * .001).astype("f4").astype("f8") * 1000, q)
    for check in (after, rounded):
        if check["folded"] or check["alternate_only"]:
            raise ValueError("Residual fold")
    moved = (p != original).any(axis=1)
    fit = data["fit"].copy()
    fit[moved] += (p[moved] - original[moved]) / mm
    return dict(data, world_mm=p, fit=fit), dict(
        before=before, after=after, float32_metres=rounded,
        moved=int(moved.sum()), locked=len(locked), patches=reports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with np.load(args.source, allow_pickle=False) as src:
        data, report = unfold(dict(src))
    with args.output.open("xb") as dst:
        np.savez_compressed(dst, **data)
    print(json.dumps(report, indent=2, allow_nan=False))
