"""Apply a compact latitude correction to the exposed seam and both lips."""
from pathlib import Path
import sys
import numpy as np
def smooth(t):
    u=np.clip(t,0.,1.)
    return u*u*(3.-2.*u)


def apply(d,amount,outer,medial,tip):
    p=d['world_mm']
    n=int(d['counts'][0])
    out=p.copy()
    for g in d['charts']:
        sign=np.sign(p[g[0,36],0])
        eye=p[n:][p[n:,0]*sign>0]
        rear=eye[eye[:,2]<np.median(eye[:,2])]
        c=np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],(rear*rear).sum(1),rcond=None)[0][:3]
        xyz=p[:n]-c
        r=np.linalg.norm(xyz,axis=1)
        t=np.arctan2(sign*xyz[:,0],xyz[:,2])
        y=xyz[:,1]-xyz[g[0,36],1]
        # Preserve the frontal minimum. Distribute the change over both lids.
        move=(-amount*smooth((t-.12)/.38)*(1-smooth((t-.94)/.62))
              +outer*np.exp(-((t-1.00)/.23)**2)
              -medial*np.exp(-((t+.91)/.55)**2)*smooth((-t-.36)/.33)
              +tip*smooth((t-1.15)/.43))
        move*=smooth((sign*p[:n,0]-14.3)/2.2)*smooth((t+1.37)/.31)*smooth((1.91-t)/.29)*smooth((23-r)/7)*smooth((6-abs(y))/4)
        ids=np.flatnonzero(abs(move)>1.e-9)
        if not ids.size: continue
        a=xyz[ids]
        lat=np.arcsin(a[:,1]/r[ids])
        dst=lat+move[ids]/r[ids]
        q=a*(np.cos(dst)/np.cos(lat))[:,None]
        q[:,1]=r[ids]*np.sin(dst)
        if np.any(out[ids]!=p[ids]) or np.max(abs(np.linalg.norm(q,axis=1)-r[ids]))>1.e-8:
            raise ValueError('Invalid radial correction')
        out[ids]=q+c
    a,b=d['contact']
    lock=np.r_[a[::75],b[::75],d['charts'][:,0,0],d['lower'][:,0,0],d['extra'].ravel()]
    if np.any(p[lock]!=out[lock]) or np.max(np.linalg.norm(out[a]-out[b],axis=1))>1.e-5:
        raise ValueError('Contact moved apart or lock changed')
    # Share coordinates before the float conversion, keeping independent indices.
    for left,right in zip(a,b):
        if left not in lock and right not in lock:
            out[left]=out[right]=(out[left]+out[right])*.5
    d['fit']+=(out-p)/d['mm']
    d['world_mm']=out


if __name__=='__main__':
    with np.load(sys.argv[1],allow_pickle=False) as f:
        data=dict(f)
    apply(data,*map(float,sys.argv[3:]))
    with Path(sys.argv[2]).open('xb') as f:
        np.savez(f,**data)








