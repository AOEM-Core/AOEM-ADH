"""Periorbital visible-depth and turning profiles on the two sides of a closed head."""
from pathlib import Path
import argparse
import json
import sys

import numpy as np
from scipy.ndimage import gaussian_filter

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'v72/studio'))
import v09_check as view
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'v73/studio'))
from section import measure
from unfold import scan


def unit(p):
    return p/np.maximum(np.linalg.norm(p, axis=-1, keepdims=True), 1.e-12)


def field(mesh, c, sign):
    q = mesh['q']
    faces = np.vstack([q[:,[0,1,2]], q[:,[0,2,3]], mesh['extra']])
    z, eye = view.raster(mesh['world_mm'], faces, 2*len(q), np.diag([sign,-1.,1.]), c)
    if not np.isfinite(z).all() or eye.any():
        raise ValueError('Visible globe or incomplete region')
    # Normals evaluated on a 0.45 mm Gaussian scale retain broad transitions
    # without confusing one triangulation diagonal with a surface crease.
    dy, dx = np.gradient(gaussian_filter(z, .45/view.STEP), view.STEP)
    normal = unit(np.stack((-dx, -dy, np.ones_like(dx)), axis=-1))
    drow, dcol = np.gradient(normal, view.STEP, axis=(0,1))
    turn = np.sqrt((drow**2+dcol**2).sum(axis=-1))
    return z, normal, np.degrees(turn)


def stats(values):
    return dict(n=int(values.size), mean=float(values.mean()),
                p95=float(np.percentile(values, 95)), maximum=float(values.max()))


def check(reference, base, trials):
    view.N = 353
    view.STEP = .125
    y, x = (np.indices((view.N, view.N))-(view.N-1)/2)*view.STEP
    out = {}
    for side in (-1, 1):
        m = measure(base, side)[-1]
        c = np.array(m['center_xyz'])
        radius = m['posterior_r']
        seam = -m['samples']['T']['y_from_center']
        floor = c[1]-base['world_mm'][np.unique(base['extra']),1].min()
        # Check the most sensitive central strip separately from the outer
        # orbital transition. Distances here are axial, not local thickness.
        masks = {
            'cap_core': (abs(x)<=4.) & (y>seam) & (y<=floor),
            'lateral_lower': (x>=.65*radius) & (x<=1.48*radius) &
                              (y>=.62*radius) & (y<=1.55*radius),
            'upper': (abs(x)<1.18*radius) & (y>=-radius) & (y<.25*radius),
            'cheek': (abs(x)<.65*radius) & (y>floor) & (y<1.7*radius)
        }
        target, goal, _ = field(reference, c, side)
        old, native, native_turn = field(base, c, side)
        result = {}
        for tag, mesh in [('baseline',base), *trials.items()]:
            z, n, turn = (old, native, native_turn) if mesh is base else field(mesh, c, side)
            diff = np.degrees(np.arccos((n*goal).sum(-1).clip(-1., 1.)))
            result[tag] = {
                zone: dict(axial_to_reference_mm=stats(abs(z[mask]-target[mask])),
                           normal_to_reference_deg=stats(diff[mask]),
                           normal_gradient_deg_per_mm=stats(turn[mask]),
                           axial_change_mm=stats(abs(z[mask]-old[mask])))
                for zone, mask in masks.items()
            }
            print(side, tag, '  '.join(f'{k} '+ ' '.join(f'{v:.3f}' for v in (
                row['axial_to_reference_mm']['mean'], row['normal_to_reference_deg']['mean'],
                row['normal_gradient_deg_per_mm']['p95'], row['axial_change_mm']['maximum']))
                for k,row in result[tag].items()))
        out[str(side)] = result
    return out


def load(path):
    with np.load(path, allow_pickle=False) as f:
        return dict(f)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('registered', type=Path)
    cli.add_argument('base', type=Path)
    cli.add_argument('output', type=Path)
    cli.add_argument('--trial', nargs=2, action='append', required=True)
    opt = cli.parse_args()
    ref, base = load(opt.registered), load(opt.base)
    tests = {k:load(p) for k,p in opt.trial}
    if 'baseline' in tests or len(tests)!=len(opt.trial):
        cli.error('Use distinct candidate names')
    for data in [ref, *tests.values()]:
        if any(not np.array_equal(data[k], base[k]) for k in ('q','extra','cage','frame','counts')):
            raise ValueError('Incompatible surface')
        n = base['counts'][0]
        if not np.array_equal(base['world_mm'][n:], data['world_mm'][n:]):
            raise ValueError('Eye positions changed')
    checks = {}
    for label, data in tests.items():
        xyz = data['world_mm']
        lock = np.r_[base['contact'].ravel(), base['lower'][:,0].ravel(), base['rim_ids']]
        if not np.array_equal(base['world_mm'][lock], xyz[lock]):
            raise ValueError('Contact or rim moved')
        checks[label] = dict(native=scan(xyz, base['q']),
                             metres32=scan((xyz*.001).astype('f4').astype(float)*1000,base['q']))
    print('Values are mean axial error, mean normal angle, P95 normal gradient, maximum axial change')
    report = dict(scope='Registered frontal surface. Normal derivatives per projected model mm, Gaussian sigma .45 mm. Same-source diagnostics.',
                  fold_checks=checks, per_side=check(ref, base, tests))
    with opt.output.open('x',encoding='utf8') as f:
        json.dump(report, f, indent=2, allow_nan=False)
