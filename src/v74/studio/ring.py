"""Shared spherical displacement for an unwelded closed lid and its support rows."""
import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import diags, eye, kron, vstack
from scipy.sparse.linalg import spsolve
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'v73/studio'))
from arc import basis


def ramp(x):
    t = np.clip(x,0.,1.)
    return t*t*t*(10+t*(6*t-15))


def field(a, grid, lower, eye_points, contact, opt):
    rear = eye_points[eye_points[:,2]<np.median(eye_points[:,2])]
    c = np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],
                        (rear**2).sum(1), rcond=None)[0][:3]
    r = np.linalg.norm(rear-c,axis=1).mean()
    sign = np.sign(c[0])
    p = (a-c)*[sign,1.,1.]
    length = np.linalg.norm(p,axis=1)
    u0 = p[grid[0]]
    left, right = u0[[0,-1],0]
    width = right-left
    centre = left+opt.bottom*width
    floor = np.interp(centre,u0[:,0],u0[:,1])+opt.offset
    n, step = 59, .90
    yaw = np.deg2rad(opt.yaw)
    profile = lambda x,z: x*np.cos(yaw)-z*np.sin(yaw)
    near = profile(*u0[36,[0,2]])
    far = profile(*u0[-1,[0,2]])
    def design(ix):
        x,y,z = p[ix].T
        longitude = np.arctan2(x,z)*r
        # The tear duct is almost radial. Longitude alone cannot resolve
        # its different attachment points along the same meridian.
        meridian = longitude + ramp(-x/(.52*r))*(x-longitude)
        return basis(meridian-.38*r,y+.24*r,n,step)
    def mobility(ix):
        x,y,z = p[ix].T
        radius = length[ix]/r
        theta = np.arctan2(x,z)
        return (ramp((theta+1.40)/.43)*ramp((2.21-theta)/.53)
                *ramp((2.03-radius)/.75)*ramp((1.30-abs(y)/r)/.62)
                *ramp((x+1.45*r)/(.41*r)))
    # An angular offset at a given meridian applies to both margins and
    # through the lid wall. Updates never linearly pull vertices off a globe.
    d1 = diags([-1.,1.],[0,1],shape=(n-1,n))
    d2 = diags([1.,-2.,1.],[0,1,2],shape=(n-2,n))
    bend = (kron(eye(n),d2.T@d2) + 3*kron(d2.T@d2,eye(n))
            + 3*kron(d1.T@d1,d1.T@d1))
    L = opt.bend*bend+.22*kron(d1.T@d1,eye(n))+.011*eye(n*n)
    M = []
    y = []
    for row,amount,height in ((grid[0],1.25,0.),(grid[4],.80,1.02),(grid[8],.68,2.11),
                              (contact,.38,-.47),(lower[0],.26,-1.12)):
        x,h,z = p[row].T
        u = (x-left)/width
        v = length[row]
        w = np.ones(len(row))*amount
        if height > 0.:
            # Upper support rows radiate past the temporal corner.
            # Keep their parameter tied to the corresponding rim column.
            u = (u0[:,0]-left)/width
        if height != 0.:
            w *= ramp((u-.035)/.17)*ramp((1.-u)/.085)
        else:
            w *= (.83+.17*ramp(u/.09)*ramp((1.-u)/.10))
        # Solve the frontal parabola in the deformed abscissa. Meridional
        # rotation changes the horizontal extent near the outer canthus.
        target = h.copy()
        for _ in range(7):
            scale = np.sqrt(np.maximum(v*v-target*target,0.)/(x*x+z*z))
            newx = x*scale
            if height > 0.:
                newx = .9*u0[:,0]+.10*newx
            front = (newx-centre)**2
            t = np.clip((profile(newx,z*scale)-near)/(far-near),0.,1.10)
            side = (right-centre)**2*t**opt.exponent
            mix = min(1.,opt.profile*(1.45 if height>0 else 1.))*ramp((u-.44)/.16)
            base = floor+height
            if height > 0.:
                base -= .52*(1-ramp(u/.25))+.42*ramp((u-.76)/.22)
            target = base+4.*opt.sag*((1-mix)*front+mix*side)/width
        shift = r*(np.arcsin(np.clip(target/v,-.9,.9))-np.arcsin(h/v))
        mat = diags(mobility(row)) @ design(row)
        M.extend([diags(w)@mat,diags(opt.slope*np.minimum(w[1:],w[:-1]))@(mat[1:]-mat[:-1])])
        y.extend([w*shift,opt.slope*np.minimum(w[1:],w[:-1])*np.diff(shift)])
    mat = vstack(M)
    coef = spsolve((mat.T@mat+L).tocsc(), mat.T@np.concatenate(y))
    active = np.flatnonzero(mobility(np.arange(len(a)))>0)
    d = opt.gain*mobility(active)*(design(active)@coef)/r
    keep = np.abs(d)>1.e-9
    d, ix = d[keep], active[keep]
    h = np.arcsin(p[ix,1]/length[ix])
    moved = p[ix]*(np.cos(h+d)/np.cos(h))[:,None]
    moved[:,1] = length[ix]*np.sin(h+d)
    err = np.max(np.abs(np.linalg.norm(moved,axis=1)-length[ix]))
    if err > 1.e-8:
        raise ValueError('Radial drift')
    print('side',int(sign),'points',len(ix),'peak travel',np.max(np.linalg.norm(moved-p[ix],axis=1)),
          'radial drift',err)
    return ix,moved*[sign,1.,1.]+c


def main(args):
    with np.load(args.source,allow_pickle=False) as f:
        data = dict(f)
    n, n0, n1 = data['counts']
    p = data['world_mm']
    out = p.copy()
    done = set()
    for grid, lower in zip(data['charts'],data['lower']):
        sign = np.sign(p[grid[0,36],0])
        globe = next(e for e in (p[n:n+n0],p[n+n0:]) if e[0,0]*sign>0)
        contact = next(i for i in np.split(data['contact'][0],2) if p[i[0],0]*sign>0)
        ix,new = field(p[:n],grid,lower,globe,contact,args)
        if done.intersection(ix):
            raise ValueError('Overlapping orbital patches')
        done.update(ix)
        out[ix] = new
    a,b = data['contact']
    gap = np.max(np.linalg.norm(out[a]-out[b],axis=1))
    if (not np.isfinite(out).all() or gap>1.e-5 or np.intersect1d(a,b).size or
        not np.array_equal(p[n:],out[n:])):
        raise ValueError('Invalid globe or contact')
    print('contact separation',gap)
    data['fit'] += (out-p)/data['mm']
    data['world_mm'] = out
    with args.output.open('xb') as f:
        np.savez(f,**data)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('source',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('--bottom',type=float,default=.438)
    cli.add_argument('--sag',type=float,default=.081)
    cli.add_argument('--bend',type=float,default=1.15)
    cli.add_argument('--slope',type=float,default=2.8)
    cli.add_argument('--gain',type=float,default=1.)
    cli.add_argument('--offset',type=float,default=0.)
    cli.add_argument('--profile',type=float,default=.46)
    cli.add_argument('--yaw',type=float,default=73.)
    cli.add_argument('--exponent',type=float,default=3.2)
    args = cli.parse_args()
    if not (.30 <= args.bottom <= .62 and .03 <= args.sag <= .14 and
            .01 <= args.bend <= 50 and 0 <= args.slope <= 8 and 0 < args.gain <= 1.2 and
            abs(args.offset) <= 1. and 0<=args.profile<=1 and 45<=args.yaw<=90 and
            1. <= args.exponent <= 5.):
        cli.error('Invalid arc or regularization parameters')
    main(args)
