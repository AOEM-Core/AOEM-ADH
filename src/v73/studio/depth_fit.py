"""Transfer broad visible depth from a registered head without changing front line directions."""
from pathlib import Path
import argparse
import sys
import numpy as np
from scipy.sparse import diags, kron, eye
from scipy.sparse.linalg import spsolve
from scipy.ndimage import gaussian_filter, map_coordinates, distance_transform_edt

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v72/studio'))
import v09_check as view


def rise(x):
    u = np.clip(x,0.,1.)
    return u**3*(10+u*(-15+6*u))


def delta_field(pts, target, tri, nface, centre, fixed, radius, args):
    blur,gain = args.blur,args.gain
    # Shared front orthographic rays. Do not fit the crease at the lash line
    # of a different closure. Exclude all fixed contacts and both outer rims.
    flip = np.diag([1.,-1.,1.])
    source,front_eye = view.raster(pts,tri,nface,flip,centre)
    ref,other_eye = view.raster(target,tri,nface,flip,centre)
    valid = np.isfinite(source)&np.isfinite(ref)&~front_eye&~other_eye
    half = (view.N-1)/2
    px = view.STEP
    y,x = np.indices(source.shape)
    X,Y = (x-half)*px,(half-y)*px
    radius_xy = np.hypot(X,Y)
    mask = np.zeros_like(valid)
    xy = (pts[fixed,:2]-centre[:2])*[1/px,-1/px]+half
    col,row = np.rint(xy).astype(int).T
    inside = (row>=0)&(row<view.N)&(col>=0)&(col<view.N)
    mask[row[inside],col[inside]] = True
    if not mask.any():
        raise ValueError('No constraints projected into the local window')
    margin = distance_transform_edt(~mask)*px
    raw = np.zeros_like(source)
    raw[valid] = ref[valid]-source[valid]
    weight = valid*rise((margin-.4)/2.)
    def smooth(arr):
        return gaussian_filter(arr,blur/px)
    fit = smooth(weight*raw)/np.maximum(smooth(weight),1.e-8)
    # A second robust pass suppresses sharp discontinuities in the target.
    confidence = weight/np.sqrt(1+((raw-fit)/.57)**2)
    field = smooth(raw*confidence)/np.maximum(smooth(confidence),1.e-8)
    taper = rise((radius*1.95-radius_xy)/(.54*radius))
    seam = rise((gaussian_filter(margin,.53/px)-.95)/4.1)
    # Do not retract tissue into the globe or inflate the internal wall.
    # A single projected offset applies to all skin layers on a given ray.
    # Reserve motion near the eye pole for a separate corneal fit.
    radial = rise((radius_xy-.65*radius)/(.57*radius))
    # Solve for a smooth extension over the protected neighbourhood.
    # A pointwise mask after a fit produces a second bulge at the lid.
    grid = np.arange(-25,26,dtype=float)
    a,b = np.meshgrid(grid,grid)
    def pick(arr):
        return map_coordinates(arr,[half-b/px,half+a/px],order=1)
    z = pick(field)
    outside = (np.hypot(a,b)>2.02*radius)|(np.abs(centre[0]+a)<11.)
    pin = (pick(margin)<2.)|(np.hypot(a,b)<.76*radius)|outside
    dof = np.flatnonzero(~pin)
    n = len(grid)
    F = diags([1.,-2.,1.], [0,1,2],shape=(n-2,n))
    G = diags([-1.,1.],[0,1],shape=(n-1,n))
    # Thin plate energy in the local physical image plane.
    lap = kron(eye(n),F.T@F)+kron(F.T@F,eye(n))+2*kron(G.T@G,G.T@G)
    freq = pick(confidence*taper*radial*seam)
    L = lap*args.stiffness+diags((freq+.09).ravel())
    coarse = np.zeros_like(a)
    coarse.flat[dof] = spsolve(L.tocsr()[dof][:,dof],(freq*z).ravel()[dof])
    field = gain*map_coordinates(coarse,[Y-grid[0],X-grid[0]],mode='constant')
    field *= rise((gaussian_filter(margin,.25/px)-.50)/1.75)
    field *= rise((radius_xy-.62*radius)/(.23*radius))
    field *= rise((2.04*radius-radius_xy)/(.26*radius))
    field *= rise((np.abs(centre[0]+X)-10.)/3.)
    return field


def fit(args):
    with np.load(args.source,allow_pickle=False) as f, np.load(args.target,allow_pickle=False) as t:
        data = dict(f)
        for k in ('q','extra','cage','frame','counts'):
            if not np.array_equal(data[k],t[k]):
                raise ValueError('Different pose or connectivity')
        target = t['world_mm']
    p = data['world_mm']
    n,n0,n1 = data['counts']
    if not np.array_equal(p[n:],target[n:]):
        raise ValueError('Globe registration is required')
    q = data['q']
    tri = np.vstack([q[:,[0,1,2]],q[:,[0,2,3]],data['extra']])
    fixed = np.unique(np.concatenate([data['charts'][:,0].ravel(),
                        data['lower'][:,0].ravel(),data['contact'].ravel()]))
    shift = np.zeros(len(p))
    for eye in (p[n:n+n0],p[n+n0:]):
        centre = eye.mean(axis=0)
        radius = np.median(np.linalg.norm(eye-centre,axis=1))
        if radius*2 >= abs(centre[0]):
            raise ValueError('Lateral windows would overlap')
        view.N = 2*int(np.ceil(radius*2.15/view.STEP))+1
        field = delta_field(p,target,tri,len(q)*2,centre,fixed,radius,args)
        gap = np.linalg.norm(p[:n]-centre,axis=1)-np.linalg.norm(eye-centre,axis=1).max()
        x,y,z = (p[:n]-centre).T
        sample = map_coordinates(field,[(view.N-1)/2-y/view.STEP,
                    (view.N-1)/2+x/view.STEP],order=3,mode='constant')
        sample *= rise((z+.7*radius)/(.74*radius))*rise((gap-.15)/3.7)
        sample[np.abs(sample)<1.e-6]=0.
        if np.any(sample[fixed]):
            raise ValueError('Protected rim too close to transition')
        shift[:n] += sample
    moved = shift!=0
    if not moved.any() or moved[n:].any() or moved[fixed].any():
        raise ValueError('Invalid displacement support')
    data['world_mm'][moved,2] += shift[moved]
    data['fit'][moved,2] += shift[moved]/data['mm']
    print('Depth-only displacement',moved.sum(),'vertices, range',shift.min(),shift.max())
    with args.dest.open('xb') as f:
        np.savez(f,**data)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for name in ('source','target','dest'):
        cli.add_argument(name,type=Path)
    cli.add_argument('--gain',type=float,default=.85)
    cli.add_argument('--blur',type=float,default=1.6)
    cli.add_argument('--stiffness',type=float,default=52.)
    opt=cli.parse_args()
    if not 1<=opt.stiffness<=2000 or not 0<opt.gain<=1 or not 1.<=opt.blur<=5.:
        cli.error('Check gain (0,1] and blur [1,5] model mm')
    fit(opt)
