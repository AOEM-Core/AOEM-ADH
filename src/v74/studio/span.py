"""Medial canthus registration and tangential expansion of the temporal lid on a fixed globe."""
from pathlib import Path
import argparse
import numpy as np
from ring import ramp


def warp(data, half_span, travel, release):
    n = data['counts'][0]
    p = data['world_mm']
    moved = p.copy()
    for grid in data['charts']:
        sign = np.sign(p[grid[0,36],0])
        def own(a):
            return next(row for row in a if p[row[0],0]*sign>0)
        contact = own(np.split(data['contact'][0],2))
        globe = p[n:][p[n:,0]*sign>0]
        rear = globe[globe[:,2]<np.median(globe[:,2])]
        c = np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],
                           (rear*rear).sum(1),rcond=None)[0][:3]
        R = np.linalg.norm(rear-c,axis=1).mean()
        local = (p[:n]-c)*[sign,1.,1.]
        x,y,z = local.T
        # Move the medial pocket as a whole, down to its inner contact.
        # Give the nasal grid room to take up the displacement.
        a = sign*p[:n,0]
        start = a[contact[0]]
        target_y = y[contact[0]]
        delta = start-half_span
        medial = (ramp((a-.15*R)/(start-.15*R))*ramp((-x-.04*R)/(.80*R))
                  *ramp((1.63*R-abs(y-target_y))/(1.22*R))*ramp((z+.05*R)/(.52*R)))
        # Move the temporal commissure around the globe rather than
        # pulling posteriorly through the sclera. Fade on the temple.
        theta = np.arctan2(x,z)
        lateral = (ramp((theta-.14)/1.43)*ramp((2.77-theta)/.91)
                   *ramp((x-.06*R)/(.53*R))*ramp((2.88*R-x)/(1.47*R))
                   *ramp((1.91*R-abs(y-target_y))/(1.46*R))
                   *ramp((z+1.95*R)/(1.5*R)))
        angle = (travel/R)*lateral
        r = np.hypot(x,z)
        dx = r*np.sin(theta+angle)-x
        dz = r*np.cos(theta+angle)-z
        # Gradually allow the turn into the canthus beyond the apex.
        # The extension is tangential at the pole and does not reduce radius.
        dx += release*lateral*ramp((theta-.90)/.80)
        # At the temple the skin leaves the globe. Continue along the
        # measured z vs x slope of the cheek, not the back of the sphere.
        transition = ramp((np.linalg.norm(local,axis=1)-1.04*R)/(.42*R))
        dx = dx*(1-transition)+.84*travel*lateral*transition
        dz = dz*(1-transition)-travel*lateral*transition
        # Bound radial loss throughout the blend, including the deep wall.
        minimum = np.sqrt(np.maximum(0.,x*x+z*z-(z+dz)**2))
        dx = np.where(lateral>0,np.maximum(dx,minimum-x),dx)
        dx -= delta*medial
        affected = (medial+lateral)>1.e-8
        ids = np.flatnonzero(affected)
        moved[ids,0] += sign*dx[ids]
        moved[ids,2] += dz[ids]
        dist = np.linalg.norm(moved[ids]-c,axis=1)-np.linalg.norm(local[ids],axis=1)
        if dist.min() < -1.e-6:
            raise ValueError('Radius loss')
        print('side',sign,'medial travel',delta,'affected',len(ids),
              'peak',np.linalg.norm(moved[ids]-p[ids],axis=1).max(),
              'contact x',moved[contact[0],0], 'lateral dz',dz[grid[0,64]])
    hi,lo = data['contact']
    if (np.max(np.linalg.norm(moved[hi]-moved[lo],axis=1))>1.e-5 or
        not np.array_equal(moved[n:],p[n:]) or not np.isfinite(moved).all()):
        raise ValueError('Invalid contact or globe motion')
    data['fit'] += (moved-p)/data['mm']
    data['world_mm'] = moved


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('src',type=Path)
    parser.add_argument('dst',type=Path)
    parser.add_argument('--half-span',required=True,type=float)
    parser.add_argument('--travel',required=True,type=float)
    parser.add_argument('--release',default=.65,type=float)
    args = parser.parse_args()
    if not (12<=args.half_span<=16.5 and 0<=args.travel<=4.5 and 0<=args.release<=2):
        parser.error('Unsupported deformation')
    with np.load(args.src,allow_pickle=False) as f:
        data = dict(f)
    warp(data,args.half_span,args.travel,args.release)
    with args.dst.open('xb') as f:
        np.savez(f,**data)
