import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.interpolate import RegularGridInterpolator

def fade(x):
    u=np.clip(x,0,1)
    return u*u*(3-2*u)

def fit(a,b,gain):
    for key in ('frame','q','extra','counts','cage'):
        if not np.array_equal(a[key],b[key]): raise ValueError(key)
    n=int(a['counts'][0])
    p=a['world_mm']
    ref=b['world_mm']
    if not np.array_equal(ref[n:],p[n:]): raise ValueError('Different globes')
    delta=np.zeros_like(p)
    for grid in a['charts']:
        side=np.sign(p[grid[0,36],0])
        x,y,z=(p[:n]*[side,1,1]).T
        weight=fade((x-28)/9)*fade((53-x)/10)*fade((y+17)/10)*fade((10-y)/10)*fade((z-51)/10)
        ids=np.flatnonzero(weight>0)
        # Estimate a smooth depth displacement in a common spatial field.
        # Paired material points sample exactly the same field.
        pts=p[ids]
        bounds=np.floor(pts.min(0))-2
        size=np.ceil(pts.max(0)-bounds).astype(int)+3
        keys=tuple(np.rint(pts-bounds).astype(int).T)
        count=np.zeros(size)
        diff=np.zeros(size)
        np.add.at(count,keys,1.)
        np.add.at(diff,keys,ref[ids,2]-z[ids])
        values=gaussian_filter(diff,2.)/np.maximum(gaussian_filter(count,2.),1.e-9)
        sample=RegularGridInterpolator(tuple(np.arange(i) for i in size),values)
        globe=p[n:][p[n:,0]*side>0]
        rear=globe[globe[:,2]<np.median(globe[:,2])]
        center=np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],(rear*rear).sum(1),rcond=None)[0][:3]
        radius=np.mean(np.linalg.norm(rear-center,axis=1))
        a0=pts-center
        r=np.linalg.norm(a0,axis=1)
        dist=gain*weight[ids]*np.maximum(0.,sample(pts-bounds))
        shifted=a0.copy()
        shifted[:,2]+=dist
        # Rotate the inner layer about the globe, gradually freeing the cheek.
        ratio=np.linalg.norm(a0[:,[0,2]],axis=1)/np.linalg.norm(shifted[:,[0,2]],axis=1)
        shifted[:,[0,2]]*=(1+(ratio-1)*fade((radius+8.-r)/5.))[:,None]
        delta[ids]=shifted-a0
    u,v=a['contact']
    if np.max(abs(delta[u]-delta[v]))>1.e-7: raise ValueError('Pair mismatch')
    a['world_mm']=p+delta
    a['fit']+=delta/a['mm']
    print('Peak depth change',delta[:,2].max())

if __name__=='__main__':
    with np.load(sys.argv[1],allow_pickle=False) as src,np.load(sys.argv[2],allow_pickle=False) as ref:
        data=dict(src)
        fit(data,ref,float(sys.argv[4]))
    with Path(sys.argv[3]).open('xb') as out: np.savez(out,**data)


