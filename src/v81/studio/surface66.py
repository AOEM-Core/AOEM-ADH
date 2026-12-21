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


def contour(data, target, gain):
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
    delta = np.zeros_like(p)
    records = []
    for sign in [-1, 1]:
        eye = p[n:][p[n:, 0]*sign > 0]
        rear = eye[eye[:, 2] < np.median(eye[:, 2])]
        c = np.linalg.lstsq(np.c_[2*rear, np.ones(len(rear))],
                            (rear**2).sum(1), rcond=None)[0][:3]
        radius = np.linalg.norm(rear-c, axis=1).mean()
        a0=np.deg2rad(66.)
        co,si=np.cos(a0),np.sin(a0)
        basis=np.array([[sign*co,0,sign*si],[0,-1.,0],[-si,0,co]])
        a, ea = view.raster(p, tri, len(q)*2, basis, c)
        b, eb = view.raster(ref, tri, len(q)*2, basis, c)
        valid = np.isfinite(a) & np.isfinite(b) & ~ea & ~eb
        err = np.subtract(b, a, out=np.zeros_like(a), where=valid)
        pts = (p[:n]-c) @ basis
        x, y, z = pts.T
        coords = (pts[:, [1, 0]]/step+center).T

        def sample(img):
            return map_coordinates(img, coords, order=1, mode='nearest')

        # Smooth clipped depth residuals separately for each camera.
        def filt(v):
            return gaussian_filter(v, 1.55/step)
        ww=valid/np.sqrt(1.+(err/1.25)**4)
        shift=sample(filt(ww*err)/np.maximum(filt(ww),1.e-8))
        front=sample(np.where(valid,a,1.e3))
        w=ease((z-front+.67)/.58)*ease((sign*p[:n,0]-34.)/10.)
        w*=ease((22.-abs(x))/9.)*ease((20.-abs(y-2.))/9.)
        from scipy.spatial import cKDTree
        lock=np.r_[data['contact'].ravel(),data['charts'][:,0].ravel(),data['lower'][:,0].ravel()]
        w*=ease((cKDTree(p[lock]).query(p[:n])[0]-.5)/4.5)
        w*=ease((np.linalg.norm(pts,axis=1)-radius-1.7)/2.)
        dz=w*gain*np.tanh(shift)
        delta[:n]+=dz[:,None]*basis[:,2]
        records.append(dict(sign=sign, moved=int(np.count_nonzero(dz)), min_mm=float(dz.min()),
                            max_mm=float(dz.max())))
    fixed = np.r_[data['contact'].ravel(), data['charts'][:, 0].ravel(),
                  data['lower'][:, 0].ravel(), data['extra'].ravel()]
    if np.any(abs(delta[fixed]) > 1.e-8) or not np.isfinite(delta).all():
        raise ValueError('Locked point moved')
    delta[fixed] = 0.
    p += delta
    data['fit'] += delta/data['mm']
    result = scan(p, q)
    if result['folded'] or result['alternate_only']:
        raise ValueError('Local fold')
    print(json.dumps(dict(changes=records, checks=result), allow_nan=False))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('source', 'registered', 'output'):
        cli.add_argument(key, type=Path)
    cli.add_argument('--gain', type=float, default=.65)
    args = cli.parse_args()
    if not 0 <= args.gain <= 1:
        cli.error('Check cheek gain')
    with np.load(args.source, allow_pickle=False) as f:
        data = dict(f)
    with np.load(args.registered, allow_pickle=False) as f:
        contour(data, f, args.gain)
    with args.output.open('xb') as f:
        np.savez(f, **data)

