"""Apply a compact latitude correction to the exposed seam and both lips."""
from pathlib import Path
import sys
import numpy as np
from signed import smooth


def apply(d,amount):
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
        # The anterior pole projects at the beginning of the visible branch.
        # Roll through the trough, then gently recover toward the temple.
        move=amount*(.15*np.exp(-((t+.02)/.22)**2)-.65*np.exp(-((t-.28)/.24)**2)
                     +.95*np.exp(-((t-1.43)/.24)**2)+.50*np.exp(-((t-.68)/.21)**2))
        move*=smooth((t+.64)/.37)*smooth((1.91-t)/.29)*smooth((23-r)/7)*smooth((6-abs(y))/4)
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
    apply(data,float(sys.argv[3]))
    with Path(sys.argv[2]).open('xb') as f:
        np.savez(f,**data)
