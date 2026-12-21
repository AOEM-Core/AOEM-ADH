"""Audit two static, identically indexed ASR meshes, without changing the scene.

blender -b --factory-startup --disable-autoexec --python-exit-code 1 \
    -P check.py -- reference.npz candidate.npz

All distances use the archive's mm/unit. Collision keys are pairs of triangle
IDs, not counts of vertices. A sample maximum is not a Hausdorff bound.
"""
import json
import sys

import numpy as np
from mathutils.bvhtree import BVHTree


def load(path):
    with np.load(path, allow_pickle=False) as src:
        p = np.asarray(src['fit'], dtype=np.float64)
        unit = float(src['mm'])
        if p.ndim != 2 or p.shape[1] != 3 or not np.isfinite(p).all():
            raise ValueError("Invalid fit")
        if not (0 < unit < np.inf):
            raise ValueError("Invalid model scale")
        topology = {}
        for key, width in [('q', 4), ('extra', 3), ('cage', 2)]:
            a = src[key]
            if (a.ndim != 2 or a.shape[1] != width or a.dtype.kind not in 'iu'
                    or not a.size or a.min() < 0 or a.max() >= len(p)
                    or not np.diff(np.sort(a, axis=1), axis=1).all()):
                raise ValueError(f"Invalid indices in {key}")
            topology[key] = a.astype(np.int64)
        rim = src['rim_ids'] if 'rim_ids' in src else None
        if rim is not None and (rim.dtype.kind not in 'iu' or rim.ndim != 1 or
                                not rim.size or rim.min() < 0 or rim.max() >= len(p)):
            raise ValueError("Invalid rim_ids")
    return p, unit, topology, rim


def stats(d):
    return dict(samples=len(d), p95_mm=float(np.percentile(d, 95)), max_mm=float(d.max()))


def delta(old, new):
    return dict(before=len(old), after=len(new), added=len(new - old),
                removed=len(old - new), examples_before=sorted(old)[:5],
                examples_added=sorted(new - old)[:5])


def ids(indices):
    return set(map(int, indices))


def dot(a, b):
    return (a * b).sum(axis=-1)


def normals(v):
    return np.cross(v[:, 1] - v[:, 0], v[:, 2] - v[:, 0])


def folds(v, indices):
    # A zero/inverted corner relative to the quad area vector, or a fold
    # >=90 degrees across the renderer's 0-2 diagonal.
    corner = np.cross(np.roll(v, -1, axis=1) - v, np.roll(v, 1, axis=1) - v)
    bad = (dot(corner, corner.sum(axis=1, keepdims=True)) <= 0).any(axis=1)
    bad |= dot(corner[:, 1], corner[:, 3]) <= 0
    return ids(indices[bad])


def bvh(p, triangles):
    return BVHTree.FromPolygons(p.tolist(), triangles.tolist(), all_triangles=True)


def collisions(p, triangles, local, tree, globe, vertices):
    patch = bvh(p, triangles[local])
    # Keep a pair once even when both triangles belong to the moving patch.
    hits = np.asarray(patch.overlap(tree), dtype=np.int64).reshape(-1, 2)
    a, b = local[hits[:, 0]], hits[:, 1]
    shared = (triangles[a, :, None] == triangles[b, None, :]).any(axis=(1, 2))
    self_hits = {(min(i, j), max(i, j)) for i, j in
                 zip(a[~shared].tolist(), b[~shared].tolist())}
    eye_hits = {(int(local[i]), j) for i, j in patch.overlap(globe)}
    # A patch entirely inside a closed globe may not intersect its shell.
    # V13's globe triangles have outward winding. Exclude float noise at contact.
    inside = set()
    depths = []
    for index in vertices:
        point = p[index]
        near, n, _, d = globe.find_nearest(point)
        if d > 1e-5 and np.dot(point - near, n) < 0:
            inside.add(int(index))
            depths.append(d)
    return self_hits, eye_hits, inside, max(depths, default=0.0)


def sample_indices(triangles):
    edges = np.stack((triangles, np.roll(triangles, 1, axis=1)), axis=-1)
    return (np.unique(triangles), np.unique(np.sort(edges.reshape(-1, 2), axis=1), axis=0))


def point_triangle(samples, v):
    # With the closest triangle identified by the float BVH, recompute the
    # distance in double precision. Outside the triangle use its closest edge.
    edges = np.roll(v, -1, axis=1) - v
    diff = samples[:, None] - v
    n = normals(v)
    area = np.linalg.norm(n, axis=1)
    unit = n / np.where(area > 0, area, 1)[:, None]
    interior = (dot(np.cross(edges, diff), unit[:, None]) >= 0).all(axis=1)
    lengths = dot(edges, edges)
    t = np.clip(dot(edges, diff) / np.where(lengths > 0, lengths, 1), 0, 1)
    d = np.linalg.norm(diff - t[:, :, None] * edges, axis=2).min(axis=1)
    return np.where(interior & (area > 0), np.abs(dot(diff[:, 0], unit)), d)


def distances(source, target, target_tree, tri, vertices, edges, faces):
    # Same material locations in both directions. Use all skin triangles as
    # targets so that the patch boundary itself cannot inflate the distances.
    def points(surface):
        return np.vstack([surface[vertices], surface[edges].mean(axis=1),
                          surface[faces].mean(axis=1)])

    samples = points(source)
    index = np.fromiter((target_tree.find_nearest(x)[2] for x in samples),
                        dtype=np.int64, count=len(samples))
    # The same material point is also on the target. Near a tie (especially
    # on an unchanged seam) the single-precision BVH can pick the other side.
    upper = np.linalg.norm(samples - points(target), axis=1)
    return stats(np.minimum(upper, point_triangle(samples, target[tri[index]])))


def check(reference, candidate):
    p0, mm, topo, rim0 = load(reference)
    p1, scale, next_topo, rim1 = load(candidate)
    if mm != scale or p0.shape != p1.shape:
        raise ValueError("Model scale or vertex count changed")
    for key in topo:
        if not np.array_equal(topo[key], next_topo[key]):
            raise ValueError(f"Index order changed in {key}")
    q, eye = topo['q'], topo['extra']
    eye_ids = np.unique(eye)
    if np.isin(q, eye_ids).any():
        raise ValueError("Skin and eyes share indices")
    moved = (p0 != p1).any(axis=1)
    if moved[eye_ids].any():
        raise ValueError("Globe moved")
    if rim0 is not None and rim1 is not None and not np.array_equal(rim0, rim1):
        raise ValueError("Rim indices changed")
    rim = rim0 if rim0 is not None else rim1
    if rim is not None and moved[rim].any():
        raise ValueError("Rim moved")
    origin = p0[eye_ids].mean(axis=0)
    p0, p1 = (p0 - origin) * mm, (p1 - origin) * mm
    region = moved.copy()
    if not moved.any():
        # Exercise the full geometry path on a self-comparison.
        eyes = p0[eye_ids]
        region = ((p0 >= eyes.min(0) - 2) & (p0 <= eyes.max(0) + 2)).all(axis=1)
    qi = np.flatnonzero(region[q].any(axis=1))
    if not len(qi):
        raise ValueError("No local skin quads")
    tri = q[:, [0, 1, 2, 0, 2, 3]].reshape(-1, 3)
    ti = (2 * qi[:, None] + np.arange(2)).ravel()
    f = tri[ti]
    vertices, edges = sample_indices(f)
    n0, n1 = normals(p0[f]), normals(p1[f])
    valid0, valid1 = dot(n0, n0) > 0, dot(n1, n1) > 0
    flipped = ti[(dot(n0, n1) <= 0) & valid0 & valid1]
    tree0, tree1, globe = bvh(p0, tri), bvh(p1, tri), bvh(p0, eye)
    before = collisions(p0, tri, ti, tree0, globe, vertices)
    after = collisions(p1, tri, ti, tree1, globe, vertices)
    return dict(
        scope='changed quads' if moved.any() else 'self test: globe bounds + 2 mm',
        mm_per_unit=mm, local_quads=len(qi), local_vertices=len(vertices),
        moved_vertices=int(moved.sum()), locked_eye_vertices=len(eye_ids),
        locked_rim_vertices=None if rim is None else len(np.unique(rim)),
        displacement=stats(np.linalg.norm(p1[moved] - p0[moved], axis=1))
        if moved.any() else dict(samples=0, p95_mm=0.0, max_mm=0.0),
        flipped_triangles=len(flipped), flipped_ids=flipped[:5].tolist(),
        degenerate_triangles=delta(ids(ti[~valid0]), ids(ti[~valid1])),
        folded_quads=delta(folds(p0[q[qi]], qi), folds(p1[q[qi]], qi)),
        nonadjacent_skin_pairs=delta(before[0], after[0]),
        skin_eye_pairs=delta(before[1], after[1]),
        inside_eye_vertices=delta(before[2], after[2]),
        max_inside_mm=dict(before=before[3], after=after[3]),
        sampling='unique vertices, edge midpoints, triangle centroids',
        candidate_to_reference=distances(p1, p0, tree0, tri, vertices, edges, f),
        reference_to_candidate=distances(p0, p1, tree1, tri, vertices, edges, f))


if __name__ == '__main__':
    paths = sys.argv[sys.argv.index('--') + 1:]
    print(json.dumps(check(*paths), allow_nan=False, indent=2))
