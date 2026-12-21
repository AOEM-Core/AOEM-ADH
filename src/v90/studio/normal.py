"""Smooth normal residuals from a registered static head outside its lid margin."""
import numpy as np
from scipy.ndimage import gaussian_filter,map_coordinates
from scipy.spatial import cKDTree
from pathlib import Path
import sys

def ramp(x):
    a=np.clip(x,0,1)
    return a*a*(3-2*a)

def fit(d,ref,gain):
    p=d['world_mm']
    q=ref['world_mm']
    n=int(d['counts'][0])
    if not all(np.array_equal(d[k],ref[k]) for k in ('frame','counts','q','extra')) or not np.array_equal(p[n:],q[n:]):
        raise ValueError('Different globe, frame or topology')
    out=p.copy()
    face=d['q']
    a,b,c,e=q[face].transpose(1,0,2)
    normals=np.zeros_like(q[:n])
    np.add.at(normals,face,np.cross(c-a,e-b)[:,None])
    normals/=np.maximum(np.linalg.norm(normals,axis=1,keepdims=True),1e-9)
    tree=cKDTree(q[:n])
    protected=np.unique(np.r_[d['charts'][:,0].ravel(),d['lower'][:,0].ravel(),d['contact'].ravel()])
    for g in d['charts']:
        s=np.sign(p[g[0,36],0])
        eye=p[n:][p[n:,0]*s>0]
        rear=eye[eye[:,2]<np.median(eye[:,2])]
        c=np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],(rear*rear).sum(1),rcond=None)[0][:3]
        radius=np.mean(np.linalg.norm(rear-c,axis=1))
        rho=np.linalg.norm(p[:n]-c,axis=1)
        ids=np.where((rho<26)&(s*p[:n,0]>10)&(p[:n,2]>c[2]-6))[0]
        u=p[ids]
        _,j=tree.query(u,k=5)
        v=normals[j]
        field=np.mean(v*np.sum((q[j]-u[:,None])*v,axis=2,keepdims=True),axis=1)
        pos=(u-c)+30
        bin_id=tuple(np.rint(pos).astype(int).T)
        def blur(x):
            grid=np.zeros((61,)*3)
            np.add.at(grid,bin_id,x)
            return map_coordinates(gaussian_filter(grid,2.),pos.T,order=1)
        w=1/np.sqrt(1+np.sum(field**2,axis=1))
        f=np.stack([blur(w*a) for a in field.T],1)/np.maximum(blur(w),1e-8)[:,None]
        dist=cKDTree(p[protected]).query(u)[0]
        mask=ramp((26-rho[ids])/7)*ramp((s*u[:,0]-10)/6)*ramp((u[:,2]-c[2]+6)/7)
        mask*=ramp((dist-.8)/4)*ramp((rho[ids]-radius-.55)/2.5)
        out[ids]+=gain*f*mask[:,None]
    if not np.array_equal(out[protected],p[protected]): raise ValueError('margin')
    print(np.linalg.norm(out-p,axis=1).max())
    d['fit']+=(out-p)/d['mm']
    d['world_mm']=out
if __name__=='__main__':
    with np.load(sys.argv[1]) as a,np.load(sys.argv[2]) as b:
        d=dict(a)
        fit(d,b,float(sys.argv[4]))
    with Path(sys.argv[3]).open('xb') as f:
        np.savez(f,**d)
