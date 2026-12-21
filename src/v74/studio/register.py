"""Fit the upright Live front projection to two visible globe silhouettes.

Run register.py SCREEN.png PREVIOUS.npz [NEW.npz]. The screenshot must show
both blue globe overlays, two long red vertical target marks and the two
short green reference strokes. Optional second mesh uses the same camera.
Pixel indices start at zero. No screenshot geometry enters the model.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import label
from scipy.optimize import least_squares
from scipy.spatial import ConvexHull, cKDTree


def globs(mesh):
    points = mesh["world_mm"]
    parts = np.split(points, np.cumsum(mesh["counts"])[:-1])[1:]
    if len(parts) != 2:
        raise ValueError("Expected two independent globes")
    return sorted(parts, key=lambda a: np.mean(a[:, 0]))


def calibrate(image, mesh):
    # Orthographic sphere supports from the mesh and image in 360 directions.
    # Robust fit tolerates narrow breaks in the blue at occluded guide marks.
    r, g, b = image.transpose(2, 0, 1)
    blue = (b > r + 45) & (b > g + 16)
    blue[:round(len(blue) * .12)] = False
    components, _ = label(blue)
    large = np.flatnonzero(np.bincount(components.ravel())[1:] > .005 * blue.size) + 1
    y, x = np.where(np.isin(components, large))
    if len(x) < .01 * blue.size:
        raise ValueError("Need visible globe overlays")
    mid = .5 * (x.max() + x.min())
    angles = np.deg2rad(np.arange(360))
    normals = np.array([np.cos(angles), np.sin(angles)])

    def support(xy):
        outline = xy[ConvexHull(xy).vertices]
        return (outline @ normals).max(axis=0)

    matrices, observed = [], []
    for eye, side in zip(globs(mesh), (x < mid, x > mid)):
        shape = support(eye[:, :2] * [1, -1])
        silhouette = support(np.column_stack([x[side], y[side]]))
        matrices.append(np.vstack([normals, shape]).T)
        observed.append(silhouette)
    A, B = np.vstack(matrices), np.concatenate(observed)
    params = least_squares(lambda w: A @ w - B,
                           np.linalg.lstsq(A, B, rcond=None)[0],
                           loss="soft_l1", f_scale=.3).x
    error = abs(A @ params - B)
    if not params[2] > 0 or np.percentile(error, 95) > 1.5:
        raise ValueError("Globe projection does not match an upright front camera")
    return params, dict(median_px=float(np.median(error)), p95_px=float(np.percentile(error, 95)),
                        rays=len(error))


def project(points, params):
    return points[..., :2] * [params[2], -params[2]] + params[:2]


def marks(image, mid):
    r, g, b = image.transpose(2, 0, 1)
    red = (r > g + 65) & (r > b + 35) & (g < 45)
    green = (g > r + 60) & (g > b + 25) & (r < 85)
    vals = []
    for mask, threshold in ((red, .2), (green, .04)):
        counts = mask.sum(axis=0)
        ids = np.flatnonzero(counts > len(mask) * threshold)
        pair = (ids[ids < mid], ids[ids > mid])
        if any(not len(idx) or np.ptp(idx) > 12 for idx in pair):
            raise ValueError("Need two distinguishable vertical marks of each colour")
        vals.append(np.array([np.median(idx) for idx in pair]))
    return vals


def guide_check(screen, source, params):
    # These coloured guide pixels did not participate in the camera solve.
    r, g, b = screen.transpose(2, 0, 1)
    orange = (r > 190) & (r > g + 60) & (g > b + 55)
    teal = (g > 135) & (g > r + 85) & (abs(b - g) < 16)
    result = {}
    for mask, key, rows in ((orange, "support", [4, 8]), (teal, "upper", [0])):
        pixel = np.column_stack(np.where(mask))[:, ::-1]
        if len(pixel):
            curve = source["world_mm"][source["charts"][:, rows, 11:65]]
            centers = project(curve, params).reshape(-1, 2)
            d = cKDTree(pixel).query(centers)[0]
            result[key] = dict(samples=len(d), median_px=float(np.median(d)),
                               p95_px=float(np.percentile(d, 95)))
    return result


def features(data):
    # The first actual contact and the first rendered vertex are different.
    points = data["world_mm"]
    charts = data["charts"]
    result = {"contact": np.split(data["contact"][0], 2),
              "upper": charts[:, 0], "lower": data["lower"][:, 0],
              "visible_upper": charts[:, 0, 11:65],
              "visible_support": charts[:, 8, 11:65]}
    return {key: sorted([a[0] for a in paths], key=lambda k: points[k, 0])
            for key, paths in result.items()}


def evaluate(mesh, ids, params, target):
    result = {}
    for name, pair in ids.items():
        points = mesh["world_mm"][pair]
        px = project(points, params)
        result[name] = dict(vertices=np.asarray(pair).tolist(), xy_px=px.tolist(),
                            x_mm=points[:, 0].tolist(), width_mm=float(np.ptp(points[:, 0])),
                            shift_to_target_px=(target - px[:, 0]).tolist(),
                            shift_to_target_mm=((target - px[:, 0]) / params[2]).tolist())
    return result


def register(image, source, trial=None):
    params, residuals = calibrate(image, source)
    target, reference = marks(image, params[0])
    ids = features(source)
    report = dict(origin_px=params[:2].tolist(), px_per_mm=float(params[2]),
                  silhouette=residuals, reference_px=reference.tolist(),
                  target_px=target.tolist(), target_mm=((target - params[0]) / params[2]).tolist(),
                  guide_check=guide_check(image, source, params),
                  original=evaluate(source, ids, params, target))
    if trial is not None:
        for k in ("contact", "charts", "lower", "counts", "q", "extra"):
            if not np.array_equal(source[k], trial[k]):
                raise ValueError("Topology differs")
        if not np.array_equal(source["world_mm"][source["counts"][0]:],
                              trial["world_mm"][source["counts"][0]:]):
            raise ValueError("Globe positions changed")
        report["trial"] = evaluate(trial, ids, params, target)
    return report


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("image", type=Path)
    cli.add_argument("source", type=Path)
    cli.add_argument("trial", nargs="?", type=Path)
    args = cli.parse_args()
    photo = np.asarray(Image.open(args.image).convert("RGB"), dtype=float)
    with np.load(args.source, allow_pickle=False) as src:
        baseline = dict(src)
    test = None
    if args.trial:
        with np.load(args.trial, allow_pickle=False) as dst:
            test = dict(dst)
    print(json.dumps(register(photo, baseline, test), indent=2, allow_nan=False))
