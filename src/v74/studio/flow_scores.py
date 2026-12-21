"""Recheck corresponding cage chords with their baseline masks, families and targets."""
import argparse
import json
from pathlib import Path
import numpy as np
import bridge
import fan
import jaw


def scores(fields, data, copies):
    p, q = data['world_mm'], data['q']
    paths = data['cage'].reshape(-1, 4, 2)
    if not np.array_equal(paths[:, 1:, 0], paths[:, :-1, 1]):
        raise ValueError('Need four linked segments per control edge')
    ends = paths[:, [0, -1], [0, 1]]
    mid = paths[:, 2, 0]
    for other in copies:
        for k in ('q', 'cage', 'contact', 'charts', 'frame', 'extra'):
            if not np.array_equal(data[k], other[k]):
                raise ValueError('Incompatible ' + k)
    points = [p] + [other['world_mm'] for other in copies]
    for side in [-1, 1]:
        for name, (angles, hull) in fields.items():
            front = name in ('brow', 'cheek')
            if front:
                project = lambda x: x * [side, 1, 1]
                region = hull[side, name]
                zmin = 46.
            else:
                project = lambda x: x[:, [2, 1, 0]] * [1, 1, side]
                region = hull
                zmin = 39. if name == 'temple' else 12.
            xyz = project(p)
            c = xyz[mid]
            inside = (fan.distance(c[:, :2], region) < 0.) & (c[:, 2] > zmin)
            if front:
                inside &= c[:, 0] > 20.
            # Keep only baseline chords whose ends and material midpoint
            # are visible on the exterior. Fix this cohort for all variants.
            patch = q[(xyz[q, 2] > zmin - 5.).all(1)]
            if (side < 0) == front:
                patch = patch[:, ::-1]
            sample = fan.trace_surface(xyz, patch[:, [0, 1, 2, 0, 2, 3]].reshape(-1, 3))
            ids = np.c_[ends[inside], mid[inside]]
            v = xyz[ids.ravel()]
            visible = (abs(sample(v) - v[:, 2]) < 1.e-5).reshape(ids.shape).all(1)
            h, k = ids[visible, :2].T
            target, _, family = fan.directions(xyz[h, :2], xyz[k, :2], angles)
            for j, group in enumerate(('row', 'column')):
                active = family == j
                if not active.any():
                    raise ValueError('No samples for ' + name)
                values = []
                for pts in points:
                    dx, dy = project(pts[k] - pts[h])[:, :2].T
                    err = np.abs(np.degrees(fan.wrap(target - np.arctan2(dy, dx))))[active]
                    values.append([float(err.mean()), float(np.percentile(err, 95))])
                yield f'{name}_{side}_{group}', dict(n=int(active.sum()), degrees=values)


def load(path):
    with np.load(path, allow_pickle=False) as f:
        return dict(f)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('front', type=Path)
    parser.add_argument('profile', type=Path)
    parser.add_argument('baseline', type=Path)
    parser.add_argument('variants', nargs='+', type=Path)
    args = parser.parse_args()
    data = load(args.baseline)
    variants = [load(f) for f in args.variants]
    front = fan.field(args.front, [480, 355.6, 6.25])
    fields = dict(brow=front, cheek=front,
                  temple=jaw.field(args.profile, [240, 398, 5.], [1151, 372, 5.58], True),
                  jaw=jaw.field(args.profile, [249, 394, 5.05], [1146, 367, 5.65]))
    out = dict(scores(fields, data, variants))
    p, q = data['world_mm'], data['q']
    x, y, z = p.T
    mask = (abs(x) < 15.6) & (y > -20) & (y < 17) & (z > 75)
    links = bridge.edges(q[mask[q].all(1)], p)
    goal = bridge.reference(bridge.sample(args.front, [400, 560, 378]), data)
    nose = [bridge.cage_directions(data, p, v['world_mm'], *links, goal) for v in variants]
    for key, group in [('horizontal', 'row'), ('vertical', 'column')]:
        cols = [nose[0][key]['before']] + [b[key]['after'] for b in nose]
        out['bridge_' + group] = dict(n=nose[0][key]['edges'],
                                      degrees=[[i['mean_deg'], i['p95_deg']] for i in cols])
    print(json.dumps(dict(note='Fixed baseline chords, mean and P95 unsigned errors in degrees. '
                           'Baseline first, then variants in argument order. Registered drawings are fit targets.',
                           scores=out), allow_nan=False))


if __name__ == '__main__':
    main()
