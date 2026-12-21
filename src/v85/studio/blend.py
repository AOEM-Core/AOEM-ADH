"""Recover pre-turn globe radii with a smooth exception at the outer commissure."""
from pathlib import Path
import numpy as np
import sys

def recover(base,data,reach,gain):
    for k in ('charts','lower','cage','frame','counts','extra','contact','q'):
        if not np.array_equal(base[k],data[k]): raise ValueError(k)
    a,p=base['world_mm'],data['world_mm']
    n=int(data['counts'][0])
    if not np.array_equal(a[n:],p[n:]): raise ValueError('Globe mismatch')
    q=p.copy()
    for grid in data['charts']:
        end=a[grid[0,-1]]
        side=np.sign(end[0])
        eye=a[n:][side*a[n:,0]>0]
        rear=eye[eye[:,2]<np.median(eye[:,2])]
        center=np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],(rear*rear).sum(1),rcond=None)[0][:3]
        ids=np.flatnonzero((side*a[:n,0]>30)&np.any(a[:n]!=p[:n],axis=1))
        old=a[ids]-center
        new=p[ids]-center
        dist=np.linalg.norm((a[ids]-end)*[1,.8,.7],axis=1)
        u=np.clip((dist-.10)/reach,0,1)
        w=gain*u*u*(3-2*u)
        ratio=np.linalg.norm(old,axis=1)/np.linalg.norm(new,axis=1)
        q[ids]+=new*(w*(ratio-1))[:,None]
    u,v=data['contact']
    if np.max(np.linalg.norm(q[u]-q[v],axis=1))>1.e-5: raise ValueError('Seam opened')
    data['fit']=data['fit']+(q-p)/data['mm']
    data['world_mm']=q
    return q

if __name__=='__main__':
    with np.load(sys.argv[1],allow_pickle=False) as b,np.load(sys.argv[2],allow_pickle=False) as a:
        d=dict(a)
        recover(b,d,*map(float,sys.argv[4:]))
    with Path(sys.argv[3]).open('xb') as f: np.savez(f,**d)

