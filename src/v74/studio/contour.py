"""Restore upper lid depth and lower cheek roll from a registered surface.

The source is the static closed pose. Keep both globes, the meeting vertices
and the two rim paths fixed. Do not transfer a displacement across the fissure.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from relief import view, ease
from unfold import scan


def contour(data, target, lower_gain):
    for key in ('counts', 'extra', 'cage', 'q', 'frame'):
        if not np.array_equal(data[key], target[key]):
            raise ValueError('Expected a registered head')
    p = data['world_mm']
    q = data['q']
    tri = np.vstack([q[:, [0, 1, 2]], q[:, [0, 2, 3]], data['extra']])
    n = int(data['counts'][0])
    ref = target['world_mm']
    if not np.array_equal(p[n:], ref[n:]):
        raise ValueError('Globe locations differ')
    step = .10
    view.N, view.STEP = 545, step
    center = (view.N-1)*.5
    delta = np.zeros(len(p))
    records = []
    for sign in [-1, 1]:
        eye = p[n:][p[n:, 0]*sign > 0]
        rear = eye[eye[:, 2] < np.median(eye[:, 2])]
        c = np.linalg.lstsq(np.c_[2*rear, np.ones(len(rear))],
                            (rear**2).sum(1), rcond=None)[0][:3]
        radius = np.linalg.norm(rear-c, axis=1).mean()
        basis = np.diag([sign, -1., 1.])
        a, ea = view.raster(p, tri, len(q)*2, basis, c)
        b, eb = view.raster(ref, tri, len(q)*2, basis, c)
        valid = np.isfinite(a) & np.isfinite(b) & ~ea & ~eb
        err = np.subtract(b, a, out=np.zeros_like(a), where=valid)
        pts = (p[:n]-c) @ basis
        x, y, z = pts.T
        coords = (pts[:, [1, 0]]/step+center).T

        def sample(img):
            return map_coordinates(img, coords, order=1, mode='nearest')

        def project(row):
            arc, = [line for line in row if p[line[len(line)//2], 0]*sign > 0]
            u, v = pts[arc, :2].T
            order = np.argsort(u)
            return lambda field: np.interp(field, u[order], v[order])

        top = project(data['charts'][:, 0])
        bottom = project(data['lower'][:, 0])
        gx = (np.arange(view.N)-center)*step
        gy = gx[:, None]

        def residual(mask, sigma, limit):
            def filt(v):
                return gaussian_filter(v, sigma/step)
            w = valid * mask
            w = w/np.sqrt(1.+(err/limit)**4)
            return sample(filt(w*err)/np.maximum(filt(w), 1.e-9))

        upper = residual(gy < top(gx)-1., 1.08, .43)
        lower = residual(gy > bottom(gx)+.3, 1.95, 2.2)
        # The upper mask peaks over the corneal axis. The lower one rolls
        # from the protected lip onto the cheek without a second bulge.
        u = ease((top(x)-y-.20)/3.25)*ease((y+10.)/5.)
        l = ease((y-bottom(x)-.08)/6.45)*ease((24.-y)/10.)
        w = ease((1.36*radius-abs(x))/(.69*radius))
        # Only the anterior surface participates. Hold the inner wall fixed.
        front = sample(np.where(valid, a, 1.e3))
        w *= ease((z-front+1.08)/.91)
        w *= ease((np.linalg.norm(pts,axis=1)-radius-.72)/.73)
        dz = w*(u*.28*np.tanh(1.28*upper/.28)+l*lower_gain*1.75*np.tanh(lower/1.75))
        dz[abs(dz)<1.e-9] = 0.
        if np.any((dz != 0) & (delta[:n] != 0)):
            raise ValueError('Patches overlap')
        delta[:n] += dz
        records.append(dict(sign=sign, moved=int(np.count_nonzero(dz)), min_mm=float(dz.min()),
                            max_mm=float(dz.max())))
    fixed = np.r_[data['contact'].ravel(), data['charts'][:, 0].ravel(),
                  data['lower'][:, 0].ravel(), data['extra'].ravel()]
    if np.any(abs(delta[fixed]) > 1.e-8) or not np.isfinite(delta).all():
        raise ValueError('Locked point moved')
    delta[fixed] = 0.
    p[:, 2] += delta
    data['fit'][:, 2] += delta/data['mm']
    result = scan(p, q)
    if result['folded'] or result['alternate_only']:
        raise ValueError('Local fold')
    print(json.dumps(dict(changes=records, checks=result), allow_nan=False))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('source', 'registered', 'output'):
        cli.add_argument(key, type=Path)
    cli.add_argument('--lower-gain', type=float, default=.65)
    args = cli.parse_args()
    if not 0 <= args.lower_gain <= 1:
        cli.error('Check cheek gain')
    with np.load(args.source, allow_pickle=False) as f:
        data = dict(f)
    with np.load(args.registered, allow_pickle=False) as f:
        contour(data, f, args.lower_gain)
    with args.output.open('xb') as f:
        np.savez(f, **data)
