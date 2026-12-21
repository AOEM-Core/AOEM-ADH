"""Re-space the static bridge grid on its current surface in front projection.

Usage: bridge.py INPUT.npz NEW.npz --image FRONT.png --anchors XL XR Y
or bridge.py INPUT.npz NEW.npz --field FIELD.json
The anchors are the image columns of the two medial canthi and their
mean image row, in an upright front view. Measurements are in model mm.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter, maximum_filter
from scipy.sparse import coo_matrix, diags, hstack, eye, vstack, block_diag
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree


def sample(image, anchors):
    """Mirror both sides and sample unsigned axis tangents from grey lines."""
    from PIL import Image
    rgb = np.array(Image.open(image).convert("RGB"), float)
    x0, x1, row = anchors
    scale = (x1 - x0) / 2
    if scale < 32 or x0 < 0 or x1 >= rgb.shape[1] or not 0 < row < rgb.shape[0]:
        raise ValueError("Need calibrated, separated inner corners")
    # Suppress coloured pen marks and their antialiased margins.
    blocked = maximum_filter(np.ptp(rgb, axis=2), size=9) > 42
    gy, gx = np.gradient(gaussian_filter(rgb.mean(2), scale * .014))
    i, j = np.indices(gy.shape)
    x, v = (j - (x0 + x1) / 2) / scale, (row - i) / scale
    ok = (~blocked) & (np.hypot(gx, gy) > 2.8) & (abs(x) < 1) & (abs(v) < 1.1)
    u, v, gx, gy = abs(x[ok]), v[ok], np.sign(x[ok]) * gx[ok], gy[ok]
    cols = np.array([0., .18, .36, .54, .72])
    rows = np.arange(-.5, .801, .16)
    fields = np.zeros((len(rows), len(cols), 2))
    count = np.zeros(fields.shape, int)
    for axis, (a, b) in enumerate(((gx, gy), (gy, gx))):
        slope = np.divide(a, b, out=np.full_like(a, np.inf), where=b != 0)
        for r, y0 in enumerate(rows):
            for c, x0 in enumerate(cols[1:], 1):
                keep = (abs(v - y0) < .23) & (abs(u - x0) < .18) & (abs(slope) < .68)
                if keep.sum() < 28:
                    raise ValueError("Too few visible lines in the bridge crop")
                count[r, c, axis] = keep.sum()
                fields[r, c, axis] = np.arctan(np.median(slope[keep]))
    return dict(cols=cols.tolist(), rows=rows.tolist(), angles=fields.tolist(), samples=count.tolist())


def reference(spec, data):
    cols, rows = np.array(spec["cols"]), np.array(spec["rows"])
    interp = RegularGridInterpolator((rows, cols), np.asarray(spec["angles"]))
    ends = data["world_mm"][data["charts"][:, 0, 0]]
    span = np.ptp(ends[:, 0]) / 2
    center = ends.mean(0)[:2]
    if not 12 < span < 23 or abs(center[0]) > 2:
        raise ValueError("Unexpected canthus registration")

    def target(centers, axis):
        x, y = ((centers[:, :2] - center) / span).T
        angles = interp((np.clip(y, rows[0], rows[-1]), np.minimum(abs(x), cols[-1])))
        return np.sign(x) * angles[np.arange(len(x)), axis]
    return target


def edges(q, p):
    # Vote on an axis with both parallel sides of each quad before
    # accepting an edge. This keeps a diagonal run near a pole from
    # being interpreted as a 90-degree turn in the reference.
    pairs = np.stack((q, np.roll(q, -1, axis=1)), 2)
    delta = np.diff(p[pairs, :2], axis=2).squeeze(2)
    delta /= np.linalg.norm(delta, axis=2, keepdims=True)
    score = delta[:, :, 0] ** 2 - delta[:, :, 1] ** 2
    sign = np.array([1, -1, 1, -1])
    votes = .25 * np.outer(score @ sign, sign)
    pair, inv = np.unique(np.sort(pairs.reshape(-1, 2), axis=1), axis=0, return_inverse=True)
    grade = np.bincount(inv.ravel(), weights=votes.ravel()) / np.bincount(inv.ravel())
    return pair, (grade < 0).astype(int), np.abs(grade)


def window(t):
    u = np.clip(t, 0, 1)
    return u * u * (3 - 2 * u)


def flow(p, q, free, target, stiffness):
    links, axis, strength = edges(q, p)
    n, m = len(p), len(links)
    D = coo_matrix((np.tile([-1., 1.], m), (np.repeat(np.arange(m), 2), links.ravel())),
                   shape=(m, n)).tocsr()
    I = eye(n, format="csr")[:, free]
    r = D @ p[:, :2]
    mid = p[links].mean(1)
    x, y = np.abs(mid[:, 0]), mid[:, 1]
    a = target(mid, axis)
    # The normals constrain direction while leaving longitudinal spacing free.
    nx = np.where(axis == 0, -np.sin(a), np.cos(a))
    ny = np.where(axis == 0, np.cos(a), -np.sin(a))
    confidence = window((13 - x) / 5.) * window((15. - y) / 7.) * window((y + 17.) / 6.)
    confidence *= window((strength - .16) / .54)
    edge = D @ I
    scale = np.maximum(np.linalg.norm(r, axis=1), .21)
    w = confidence / scale
    data = hstack([diags(w * nx) @ edge, diags(w * ny) @ edge])
    rhs = -w * (nx * r[:, 0] + ny * r[:, 1])
    # Smooth the displacement inside both families of grid lines.
    lap = D.T @ edge
    reg = vstack([.08 * I, diags(.38 / scale) @ edge, stiffness * lap])
    A = vstack([data, block_diag([reg, reg])], format="csr")
    b = np.pad(rhs, (0, A.shape[0] - len(rhs)))
    shift = spsolve((A.T @ A).tocsc(), A.T @ b)
    return shift.reshape(2, -1).T


def reproject(p, q, xy):
    """Locate each trial point on an actual triangle of the original mesh."""
    tri = p[q[:, [0, 1, 2, 0, 2, 3]].reshape(-1, 3)]
    centers = tri[:, :, :2].mean(1)
    radius = np.linalg.norm(tri[:, :, :2] - centers[:, None], axis=2).max()
    groups = cKDTree(centers).query_ball_point(xy, radius + 1e-8)
    rows = np.repeat(np.arange(len(xy)), [len(g) for g in groups])
    origin, a, b = np.moveaxis(tri[np.concatenate(groups).astype(int)], 1, 0)
    a, b, r = a - origin, b - origin, xy[rows] - origin[:, :2]

    def cross(u, v):
        return u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
    det = cross(a, b)
    if not np.all(det > 1e-8):
        raise ValueError("Source bridge must be a front-facing height field")
    u, v = cross(r, b) / det, cross(a, r) / det
    ok = (u >= -1e-8) & (v >= -1e-8) & (u + v <= 1 + 1e-8)
    if np.unique(rows[ok]).size != len(xy):
        raise ValueError("Point left the source bridge")
    z = np.empty(len(xy))
    z[rows[ok]] = (origin[:, 2] + u * a[:, 2] + v * b[:, 2])[ok]
    return np.column_stack([xy, z])


def norms(p, q):
    a = p[q]
    return np.cross(np.roll(a, 1, axis=1) - a, np.roll(a, -1, axis=1) - a)


def check(p, old, q):
    n = norms(p, q)
    start = np.linalg.norm(old, axis=2)
    size = np.linalg.norm(n, axis=2)
    ratio = size / start
    cosine = np.sum(n * old, axis=2) / (size * start)
    return (ratio.min() > .55 and ratio.max() < 1.85 and cosine.min() > .95 and
            np.all(np.sum(n[:, :2] * n[:, 2:], axis=2) > 0))


def measure(p, out, links, axis, target):
    centers = p[links].mean(1)
    x, y = centers[:, 0], centers[:, 1]
    inside = (abs(x) < 10.) & (y > -12.) & (y < 7.)
    summary = {}
    for j, key in enumerate(("horizontal", "vertical")):
        active = inside & (axis == j)
        goal = target(centers, axis)[active]
        summary[key] = dict(edges=int(active.sum()))
        for name, points in (("before", p), ("after", out)):
            u = np.diff(points[links[active], :2], axis=1)[:, 0]
            angle = np.arctan2(u[:, 1 - j], u[:, j])
            err = np.abs(np.rad2deg((angle - goal + np.pi / 2) % np.pi - np.pi / 2))
            summary[key][name] = dict(mean_deg=float(err.mean()), p95_deg=float(np.percentile(err, 95)))
    return summary


def cage_directions(data, p, trial, pair, axis, quality, target):
    # Assign the direction of a coarse chord by votes of the four
    # original fine edges, so a steep arch keeps its row classification.
    paths = data["cage"].reshape(-1, 4, 2)
    spans = paths[:, [0, -1], [0, 1]]
    mid = p[spans].mean(1)
    inside = (abs(mid[:, 0]) < 10.) & (mid[:, 1] > -12.) & (mid[:, 1] < 7.) & (mid[:, 2] > 77.)
    votes = {tuple(edge): vote for edge, vote in zip(pair, quality * (1 - 2 * axis))}
    sign = np.array([sum(votes[tuple(sorted(e))] for e in chain) for chain in paths[inside]])
    return measure(p, trial, spans[inside], (sign < 0).astype(int), target)


def fit(data, spec, stiffness, gain):
    p, q = data["world_mm"], data["q"]
    x, y, z = p.T
    fixed = np.zeros(len(p), bool)
    for a in (data["extra"], data["rim_ids"], data["contact"], data["charts"][:, :9], data["lower"][:, 0]):
        fixed[a] = True
    # Bound the height field by the actual medial rim after registration.
    # The corner itself folds away from the camera and is not a height field.
    border = min(15.6, np.min(abs(x[data["charts"][:,0,0]]))-.84)
    free = (~fixed) & (abs(x) < border-1.65) & (y > -18) & (y < 15) & (z > 77)
    region = (abs(x) < border) & (y > -20) & (y < 17) & (z > 75)
    faces = q[region[q].all(1)]
    ids, rel = np.unique(faces, return_inverse=True)
    local = rel.reshape(faces.shape)
    if free.sum() != free[ids].sum():
        raise ValueError("Free vertex outside the bridge")
    target = reference(spec, data)
    delta = flow(p[ids], local, free[ids], target, stiffness)
    moved = ids[free[ids]]
    touched = q[free[q].any(1)]
    old = norms(p, touched)
    trial = p.copy()
    for t in gain * .8 ** np.arange(15):
        xy = p[moved, :2] + t * delta
        if abs(xy[:, 0]).max() >= 14:
            continue
        trial[moved] = reproject(p, faces, xy)
        if check(trial, old, touched):
            break
    else:
        raise ValueError("Cannot re-space the grid safely")
    if np.any(trial[fixed] != p[fixed]):
        raise ValueError("A locked region moved")
    shift = trial[moved] - p[moved]
    data["fit"][moved] += shift / data["mm"]
    data["world_mm"] = trial
    pair, axis, quality = edges(faces, p)
    return dict(gain=float(t), vertices=len(moved), peak_mm=float(np.linalg.norm(shift, axis=1).max()),
                directions=measure(p, trial, pair, axis, target),
                coarse_chords=cage_directions(data, p, trial, pair, axis, quality, target))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("dest", type=Path)
    choices = cli.add_mutually_exclusive_group(required=True)
    choices.add_argument("--image", type=Path)
    choices.add_argument("--field", type=Path)
    cli.add_argument("--anchors", type=float, nargs=3)
    cli.add_argument("--save-field", type=Path)
    cli.add_argument("--gain", type=float, default=1.)
    cli.add_argument("--stiffness", type=float, default=4.)
    args = cli.parse_args()
    if args.image:
        if not args.anchors:
            cli.error("Image input requires --anchors")
        spec = sample(args.image, args.anchors)
        if args.save_field:
            with args.save_field.open("x", encoding="utf-8") as f:
                json.dump(spec, f, allow_nan=False)
    else:
        spec = json.loads(args.field.read_text(encoding="utf-8-sig"))
    with np.load(args.source, allow_pickle=False) as src:
        data = dict(src)
    report = fit(data, spec, args.stiffness, args.gain)
    with args.dest.open("xb") as f:
        np.savez_compressed(f, **data)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
