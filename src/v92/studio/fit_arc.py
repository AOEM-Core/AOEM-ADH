"""Joint constrained frontal residual and oblique slope fit on paired static lids."""
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.optimize import minimize,LinearConstraint
from pathlib import Path
import sys,json

def ramp(t):
    u=np.clip(t,0,1)
    return u*u*(3-2*u)

def solve(p,row,c,s,ref,dark,target,low,weight):
    X,H,Z=p[row].T
    x=s*X
    u=(x-x[0])/np.ptp(x)
    screen=x*np.cos(np.radians(73))-Z*np.sin(np.radians(73))
    start=15+screen[15:38].argmin()
    if np.any(np.diff(screen[start:65])<=0): raise ValueError('fold')
    grid=np.linspace(0,1,101)
    def basis(xp,xs):
        return np.stack([np.interp(xs,xp,e) for e in np.eye(len(xp))],1)
    I=np.eye(len(x))
    B=I[:,18:65]
    V=basis(u,grid)
    span=screen[64]-screen[start]
    S=np.diff(basis(screen[start:65],screen[start]+span*np.arange(32,369,42)/400)@I[start:65],axis=0)
    D=np.diff(I,axis=0)
    front=np.polyval(ref['joint']['height_coeffs'],grid)*np.ptp(x)
    delta=np.interp(grid,dark['u'],dark['lift'])*np.ptp(x)-front
    mean=V-V.mean(0)
    sg=np.tan(np.radians(target))*span*.105
    M=np.vstack([mean,1.25*mean,weight*np.ones(8)[:,None]*S,4*np.diff(D,axis=0),.6*I])
    v=V@H-front
    rhs=np.r_[v.mean()-v,1.25*(delta.mean()-delta),weight*np.ones(8)*(sg-S@H),np.zeros(2*len(x)-2)]
    M=M@B
    slope=D[17:64]*np.where(np.arange(17,64)<low,-1.,1.)[:,None]
    depth_derivative=-(screen-(s*c[0]*np.cos(np.radians(73))-c[2]*np.sin(np.radians(73))))*(H-c[1])/np.maximum((X-c[0])**2+(Z-c[2])**2,.1)
    J=D[start:33]
    A=np.vstack([slope,J*depth_derivative,-S[:1],D,-D,I[45:56],-S[1:2]])
    bound=np.r_[.0009-slope@H,.003-J@screen,.031+S[:1]@H,np.full(2*len(D),-.062),np.linspace(-.025,.06,11),S[1:2]@H-.208]
    weights=np.ones(len(rhs))
    weights[202:210]=.02
    def objective(a):
        residual=M@a-rhs
        err=(S@B)@a+S@H-sg
        cost=np.hypot(.008,err)
        return (weights@residual**2+weight*cost.sum(),
                2*M.T@(weights*residual)+weight*(S@B).T@(err/cost))
    sol=minimize(objective,np.zeros(B.shape[1]),
                 jac=True,method='SLSQP',bounds=[(-.23,.23)]*B.shape[1],
                 constraints=LinearConstraint(A@B,bound,np.inf),options={'ftol':1e-9,'maxiter':700})
    if not sol.success: raise ValueError(sol.message)
    return B@sol.x

def apply(d,report,targets,low,weight):
    p=d['world_mm']
    n=int(d['counts'][0])
    out=p.copy()
    for g in d['charts']:
        s=np.sign(p[g[0,36],0])
        eye=p[n:][p[n:,0]*s>0]
        rear=eye[eye[:,2]<np.median(eye[:,2])]
        c=np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],(rear*rear).sum(1),rcond=None)[0][:3]
        x,y,z=(p[:n]-c).T
        angle=np.arctan2(s*x,z)
        r=np.sqrt(x*x+y*y+z*z)
        h=p[:n,1]-p[g[0,35],1]
        row=g[0]
        ref=next(v for v in report['reference'] if v['sign']==s)
        dark=next(v['dark'] for v in report['candidate'] if v['sign']==s)
        target=next(v['target'] for v in targets if v['side']==s and v['yaw']==73 and v['pitch']==0)
        dy=solve(p,row,c,s,ref,dark,target,low,weight)
        aa=angle[row[17:66]]
        curve=PchipInterpolator(aa,dy[17:66])
        w=ramp((25-r)/7)*ramp((11-abs(h))/7)*ramp((s*p[:n,0]-11)/5)
        shift=w*curve(np.clip(angle,aa[0],aa[-1]))
        ids=np.flatnonzero(abs(shift)>1e-9)
        a=np.hypot(x[ids],z[ids])
        t=np.arctan2(y[ids],a)+shift[ids]/r[ids]
        out[ids]=np.stack([x[ids]*r[ids]*np.cos(t)/a,r[ids]*np.sin(t),z[ids]*r[ids]*np.cos(t)/a],1)+c
        print(s,dy.min(),dy.max(),np.where(np.diff(np.sign(np.diff(out[row[12:65],1])))!=0)[0]+13)
    u,l=d['contact']
    if not np.array_equal(out[u],out[l]): raise ValueError('contact')
    d['fit']+=(out-p)/d['mm']
    d['world_mm']=out
if __name__=='__main__':
    with np.load(sys.argv[1]) as src:
        d=dict(src)
    apply(d,json.loads(Path(sys.argv[2]).read_text()),[json.loads(v) for v in Path(sys.argv[3]).read_text().splitlines()],int(sys.argv[5]),float(sys.argv[6]))
    with Path(sys.argv[4]).open('xb') as f:
        np.savez(f,**d)



