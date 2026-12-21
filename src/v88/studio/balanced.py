"""Adjust static eyelid latitude around a measured anterior minimum."""
from pathlib import Path
import sys
import numpy as np
def smooth(t):
    u=np.clip(t,0.,1.)
    return u*u*(3.-2.*u)


from scipy.optimize import minimize, LinearConstraint
from scipy.interpolate import PchipInterpolator
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v74/studio'))
from front_arc import read
from arc import read_guides

def apply(d,front,guide,config,strength):
    refs=read(Path(front))
    yaw,fields=read_guides(Path(guide),Path(config))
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
        # Both projections sample the same 3D upper rim.
        row=g[0]
        edge=p[row]
        x=sign*edge[:,0]
        z=x*np.cos(yaw)-edge[:,2]*np.sin(yaw)
        start=15+z[15:38].argmin()
        if np.any(np.diff(z[start:65])<=0): raise ValueError('Side reversal')
        h=edge[:,1]
        anchors=np.arange(31,66)
        B=np.eye(len(row))[:,anchors]
        def interp(xp,stations):
            return np.stack([np.interp(stations,xp,u) for u in np.eye(len(xp))],1)
        u=np.arange(32,369,42)/400
        span=z[64]-z[start]
        side=interp(z[start:65],z[start]+u*span)@np.eye(len(row))[start:65]
        side_goal=fields[0](u)*span
        front_span=x[-1]-x[0]
        f=np.linspace(0,1,21)
        view=interp(x,x[0]+f*front_span)
        coeff=next(v['joint']['height_coeffs'] for v in refs if v['sign']==sign)
        fg=np.polyval(coeff,f)*front_span
        D=np.diff(np.eye(len(row)),axis=0)
        S=np.diff(side,axis=0)
        V=np.diff(view,axis=0)
        M=np.vstack([strength*S@B,1.4*V@B,3.8*D.T@D@B,.43*B])
        rhs=np.r_[strength*np.clip(np.diff(side_goal)-S@h,-.05,.13),1.4*np.clip(np.diff(fg)-V@h,-.075,.075),np.zeros(2*len(row))]
        low=30+np.argmin(h[30:41])
        slopes=D[29:67]*np.where(np.arange(29,67)<low,-1,1)[:,None]
        original=slopes@h
        con=LinearConstraint(slopes@B,-.78*original,np.inf)
        sol=minimize(lambda a:np.sum((M@a-rhs)**2),np.zeros(len(anchors)),
                     jac=lambda a:2*M.T@(M@a-rhs),method='SLSQP',
                     bounds=[(0.,.10) if i>40 else (0.,.014) for i in anchors],constraints=con,
                     options={'ftol':1.e-11,'maxiter':300})
        if not sol.success: raise ValueError(sol.message)
        tx=t[row[29:68]]
        shift=(B@sol.x)[29:68]
        move=PchipInterpolator(tx,shift)(np.clip(t,tx[0],tx[-1]))
        print(sign,low,round(shift.min(),4),round(shift.max(),4))
        move*=smooth((sign*p[:n,0]-14.3)/2.2)*smooth((t+.72)/.12)*smooth((1.91-t)/.29)*smooth((23-r)/7)*smooth((6-abs(y))/4)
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
    apply(data,*sys.argv[3:6],float(sys.argv[6]))
    with Path(sys.argv[2]).open('xb') as f:
        np.savez(f,**data)





