"""Match the peripheral orbital surface to a registered mesh while retaining the central lower cap."""
from pathlib import Path
import argparse
import json
import sys

import numpy as np
from scipy import sparse as sp
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'v72/studio'))
import v09_check as view


def ease(u):
    u = np.clip(u, 0., 1.)
    return u**3*(10+u*(6*u-15))


def energy(size, step):
    """Squared gradient and Hessian energies on a physical grid."""
    def diff(v):
        return sp.kron(sp.eye(size), v), sp.kron(v, sp.eye(size))
    d = sp.diags([-1., 1.], [0, 1], shape=(size-1, size))/step
    f = sp.diags([1., -2., 1.], [0, 1, 2], shape=(size-2, size))/step**2
    g = sp.vstack(diff(d), format='csr')
    h = sp.vstack((*diff(f), np.sqrt(2.)*sp.kron(d, d)), format='csr')
    return g.T @ g, h


def solve(data, target, eye, opt):
    p = data['world_mm']
    n = int(data['counts'][0])
    q = data['q']
    rear = eye[eye[:, 2] < np.median(eye[:, 2])]
    c = np.linalg.lstsq(np.c_[2*rear, np.ones(len(rear))],
                        np.sum(rear**2, 1), rcond=None)[0][:3]
    radius = np.linalg.norm(rear-c, axis=1).mean()
    side = np.sign(c[0])
    if abs(c[0]) < 2*radius:
        raise ValueError('Expected separated orbits')
    # Use a common displacement field in the visible plane. The radial
    # safety taper below independently limits its effect on the inner wall.
    basis = np.diag([side, -1., 1.])
    v = (p[:n]-c) @ basis
    hard_ids = np.unique(np.r_[data['charts'][:, :9].ravel(),
                               data['lower'][:, 0].ravel(), data['contact'].ravel()])
    locked = v[hard_ids, :2]
    step = .65
    half = int(np.ceil(2.55*radius/step))
    size = half*2+1
    y, x = (np.indices((size, size))-half)*step
    # Use the visible surface at a finer pitch than the displacement lattice.
    # The fitting views are frontal only. No oblique frames enter the solver.
    sub = 6
    view.STEP = step/sub
    view.N = half*2*sub+1
    tri = np.vstack([q[:, [0, 1, 2]], q[:, [0, 2, 3]], data['extra']])
    a, ea = view.raster(p, tri, len(q)*2, basis, c)
    b, eb = view.raster(target, tri, len(q)*2, basis, c)
    valid = np.isfinite(a) & np.isfinite(b) & ~ea & ~eb
    raw = np.subtract(b, a, out=np.zeros_like(b), where=valid)
    def blur(t):
        return gaussian_filter(t.astype(float), opt.sigma/view.STEP)
    preliminary = blur(raw)/np.maximum(blur(valid), 1.e-9)
    robust = valid/np.sqrt(1.+((raw-preliminary)/.52)**2)
    w = blur(robust)
    z = (blur(raw*robust)/np.maximum(w, 1.e-9))[::sub, ::sub]
    # B-spline coefficients within the tensor support of a protected point
    # are eliminated instead of masking a nonzero displacement afterwards.
    distance = cKDTree(locked).query(np.c_[x.ravel(), y.ravel()], p=np.inf)[0].reshape(x.shape)
    fixed = ((distance <= 2.01*step) | (abs(c[0])+x < 11.8) |
             (np.hypot(x, y) >= 2.28*radius) | (y < -1.5*radius))
    if not fixed[0].all() or not fixed[-1].all():
        raise ValueError('Grid boundary')
    use = np.flatnonzero(~fixed)
    # The centre of the lower lid is already supported. Penalize recession
    # there even if the historical surface is hollow. Ease across the cheek.
    cap = ease((y-.20*radius)/(.34*radius))*ease((.88*radius-abs(x))/(.55*radius))
    cap *= ease((2.22*radius-y)/(.9*radius))
    edge = ease((2.21*radius-np.hypot(x, y))/(.45*radius))
    coef = w[::sub, ::sub]*edge
    grad, hess = energy(size, step)
    L = (opt.slope*grad+opt.bend*(hess.T @ hess)).tocsr()[use][:, use]
    # Also penalize curvature of the *resulting* surface where the temporal
    # cheek meets the orbital rim. Mask out the margin and lash crease.
    observed = blur(np.where(valid, a, 0.))/np.maximum(blur(valid), 1.e-9)
    surface = observed[::sub, ::sub]
    region = (ease((x/radius-.42)/.47)*ease((1.9-x/radius)/.46)*
              ease((y/radius-.52)/.41)*ease((1.94-y/radius)/.5))
    mask = np.r_[region[:, 1:-1].ravel(), region[1:-1].ravel(),
                 (.5*(region[:-1,:-1]+region[1:,1:])).ravel()]
    fair = (hess.T @ sp.diags(mask*opt.fair) @ hess).tocsr()
    L = L+fair[use][:, use]
    rhs = -(fair @ surface.ravel())[use]
    def pick(t):
        return t.ravel()[use]
    delta = np.zeros_like(x)
    for _ in range(5):
        # Iteratively reweighted residuals suppress mismatched lid creases.
        weight = coef/np.sqrt(1.+((delta-z)/1.0)**2)
        resist = .045+opt.support*cap*np.where(z<0., 1., .15)
        delta.flat[use] = spsolve(L+sp.diags(pick(weight+resist)), pick(weight*z)+rhs)
    u = np.linalg.norm(eye-c, axis=1).max()
    gate = ease((v[:, 2]+.85*radius)/(.73*radius))
    # Protect deep structures and leave room for a measured corneal apex.
    gate *= ease((np.linalg.norm(v, axis=1)-u-.04)/1.50)
    dz = gate*map_coordinates(delta, (v[:, [1, 0]]/step+half).T,
                              prefilter=False, order=3, mode='constant')
    dz[np.abs(dz)<1.e-8] = 0.
    if np.any(dz[hard_ids]) or not np.isfinite(dz).all():
        raise ValueError('Constraint failure')
    active = dz != 0
    if not active.any():
        raise ValueError('No skin updates')
    return dz, dict(side=int(side), centre_mm=c.tolist(), radius_mm=float(radius),
                    protected_points=len(hard_ids), moved=int(active.sum()),
                    low_mm=float(dz.min()), high_mm=float(dz.max()),
                    low_xyz=p[dz.argmin()].tolist(), high_xyz=p[dz.argmax()].tolist(),
                    coefficient_peak_slope=float(np.hypot(*np.gradient(delta, step)).max()))


def run(args):
    with np.load(args.source, allow_pickle=False) as f:
        data = dict(f)
    with np.load(args.target, allow_pickle=False) as t:
        if any(not np.array_equal(data[k], t[k]) for k in ('q','cage','frame','extra','counts')):
            raise ValueError('Pose or topology changed')
        target = t['world_mm']
    p = data['world_mm']
    n, n0, n1 = data['counts']
    if (p.shape != (n+n0+n1,3) or p.shape != target.shape or
        not np.array_equal(p[n:],target[n:]) or not np.isfinite([p,target]).all()):
        raise ValueError('Expected registered closed snapshots with locked globes')
    shift = np.zeros(n)
    for eye in (p[n:n+n0],p[n+n0:]):
        change, report = solve(data, target, eye, args)
        print(json.dumps(report, allow_nan=False))
        if np.any((shift != 0) & (change != 0)):
            raise ValueError('Overlapping patches')
        shift += change
    p[:n,2] += shift
    data['fit'][:n,2] += shift/data['mm']
    with args.output.open('xb') as f:
        np.savez(f,**data)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ('source','target','output'):
        cli.add_argument(k, type=Path)
    cli.add_argument('--bend', type=float, default=9.)
    cli.add_argument('--slope', type=float, default=.8)
    cli.add_argument('--sigma', type=float, default=.75)
    cli.add_argument('--support', type=float, default=48.)
    cli.add_argument('--fair', type=float, default=0.)
    args = cli.parse_args()
    if not (1 <= args.bend <= 250 and .1 <= args.slope <= 20 and
            .3 <= args.sigma <= 3 and 1 <= args.support <= 100 and 0 <= args.fair <= 250):
        cli.error('Check smoothing and support parameters')
    run(args)
