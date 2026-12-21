"""Redistribute support rows along existing lid columns while preserving the contact strip."""
import sys
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter1d

def ramp(t):
    a=np.clip(t,0,1)
    return a*a*(3-2*a)

def score(p,g):
    for k in (4,8,12):
        v=p[g[k,21:57]]
        a=np.degrees(np.arctan2(np.diff(v[:,1]),np.abs(np.diff(v[:,0]))))
        u=p[g[0,21:57]]
        b=np.degrees(np.arctan2(np.diff(u[:,1]),np.abs(np.diff(u[:,0]))))
        print(k,round(np.abs(a-b).mean(),3),round(np.abs(np.diff(a)).mean(),3),np.where(np.diff(np.sign(a))!=0)[0]+22)

def fit(d,gain):
    p=d['world_mm']
    out=p.copy()
    for g in d['charts']:
        score(p,g)
        row,col=np.indices(g.shape)
        y=p[g,1]
        # Separate broad aperture shape from small local waves in row spacing.
        spacing=y-y[:1]
        base=gaussian_filter1d(spacing,11,axis=1)
        target=gaussian_filter1d(y[:1],5,axis=1)+base
        fade=ramp((col-13)/9)*ramp((64-col)/10)*ramp(row/4)*ramp((22-row)/12)
        shift=(target-y)*fade*gain
        for j in range(14,64):
            ids=g[:25,j]
            xyz=p[ids]
            arc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(xyz,axis=0),axis=1))]
            # Use arclength when the column turns over toward the corner.
            lifted=arc+shift[:25,j]
            if np.all(np.diff(xyz[:,1])>0):
                lifted=PchipInterpolator(xyz[:,1],arc)(xyz[:,1]+shift[:25,j])
            if np.any(np.diff(lifted)<.38*np.diff(arc)):
                raise ValueError('Compressed column')
            out[ids[1:22]]=PchipInterpolator(arc,xyz,axis=0)(lifted[1:22])
        score(out,g)
    lock=np.r_[d['lower'].ravel(),d['contact'].ravel(),d['charts'][:,0].ravel(),d['extra'].ravel()]
    if not np.array_equal(out[lock],p[lock]): raise ValueError('protected geometry moved')
    d['fit']+=(out-p)/d['mm']
    d['world_mm']=out
    print('max',np.linalg.norm(out-p,axis=1).max())
if __name__=='__main__':
    with np.load(sys.argv[1]) as f:
        d=dict(f)
    fit(d,float(sys.argv[3]))
    with Path(sys.argv[2]).open('xb') as f:
        np.savez(f,**d)


