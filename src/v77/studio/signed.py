"""Static tangent fit with soft frontal constraints and exact medial locks."""
import sys
from pathlib import Path
import numpy as np
from scipy.sparse import diags,eye,kron,vstack
from scipy.sparse.linalg import spsolve
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v73/studio'))
from arc import basis, read_guides, smooth
from turns import measure

def fit(p,g,c,r,yaw,fields,weight,front):
    sign=np.sign(c[0])
    xyz=p-c
    rad=np.linalg.norm(xyz,axis=1)
    t=np.arctan2(sign*xyz[:,0],xyz[:,2])
    y=xyz[:,1]
    n=47
    def B(i):
        return basis((t[i]-.75)*r,y[i]+4,n,.92)
    def project(i):
        return sign*p[i,0]*np.cos(yaw)-p[i,2]*np.sin(yaw)
    origin=project(g[0,15:38]).min()
    width=project(g[0,64])-origin
    A,b=[],[]
    for m,row in enumerate(g[[0,4,8]]):
        ids=row[24:69]
        s=(project(ids)-origin)/width
        mid=(s[1:]+s[:-1])*.5
        want=fields[m].derivative()(mid.clip(0,1 if not m else .91))*np.diff(s)*width
        jac=diags(np.hypot(xyz[ids,0],xyz[ids,2])/r)@B(ids)
        w=8*smooth((np.arange(24,68)-29)/7)*smooth((68-np.arange(24,68))/6)
        # Retain the frontal trough and give the lateral sweep independent freedom.
        pos=(p[ids,0]-p[row[0],0])/(p[row[-1],0]-p[row[0],0])
        center=np.exp(-.5*((pos-.445)/.107)**2)
        hold=diags(.55+weight*center+2.6*np.exp(-.5*((pos-.62)/.05)**2)) if not m else .72
        if not m:
            # Blend the signed profile derivative with the frontal tangent.
            frontal=.324*np.ptp(p[row,0])*(pos-.44)**2
            # Near the apparent pole a negative slope is meaningful.
            # Target chord length scales with the projected sampling pitch.
            blend=.38-.29*smooth((pos[:-1]-.52)/.21)
            want=(1-blend)*want+blend*np.diff(frontal)
            w*=1.27+.28*np.exp(-.5*((pos[:-1]-.56)/.077)**2)
            if front:
                height=y[row].min()+frontal
                scale=front*smooth((pos-.40)/.26)*smooth((1-pos)/.12)
                A.append(diags(scale)@jac)
                b.append(scale*(height-y[ids]))
        A.extend([diags(w)@(jac[1:]-jac[:-1]),hold@jac if not m else hold*jac])
        b.extend([w*(want-np.diff(y[ids])),np.zeros(len(ids))])
    M=vstack(A)
    L=diags([1.,-2.,1.],[0,1,2],shape=(n-2,n))
    H=M.T@M+.16*kron(eye(n),L.T@L)+.6*kron(L.T@L,eye(n))+.018*eye(n*n)
    coef=spsolve(H.tocsc(),M.T@np.concatenate(b))
    gate=smooth((t+.36)/.49)*smooth((1.98-t)/.54)*smooth((2.-rad/r)/.64)*smooth((1.32-abs(y)/r)/.72)
    i=np.where(gate>0)[0]
    dh=gate[i]*(B(i)@coef)/r
    h=np.arcsin(y[i]/rad[i])
    q=xyz[i]*(np.cos(h+dh)/np.cos(h))[:,None]
    q[:,1]=rad[i]*np.sin(h+dh)
    if np.max(abs(np.linalg.norm(q,axis=1)-rad[i]))>1.e-8:
        raise ValueError('Radius drift')
    return i,q+c

def run(src,image,cfg,dst,weight,front=0.):
    yaw,fields=read_guides(image,cfg)
    with np.load(src,allow_pickle=False) as f:
        d=dict(f)
    p=d['world_mm']
    n=int(d['counts'][0])
    out=p.copy()
    for grid in d['charts']:
        e=p[n:][p[n:,0]*p[grid[0,36],0]>0]
        e=e[e[:,2]<np.median(e[:,2])]
        c=np.linalg.lstsq(np.c_[2*e,np.ones(len(e))],(e*e).sum(1),rcond=None)[0][:3]
        r=np.linalg.norm(e-c,axis=1).mean()
        ix,q=fit(p[:n],grid,c,r,yaw,fields,weight,front)
        if np.any(out[ix]!=p[ix]):
            raise ValueError('Overlapping edits')
        out[ix]=q
    a,b=d['contact']
    locked=np.r_[a[::75],b[::75],d['charts'][:,0,0],d['lower'][:,0,0],d['extra'].ravel()]
    if np.any(p[locked]!=out[locked]) or not np.isfinite(out).all() or np.max(np.linalg.norm(out[a]-out[b],axis=1))>1.e-5:
        raise ValueError('Locks failed')
    d['fit']+=(out-p)/d['mm']
    d['world_mm']=out
    print(weight,measure(d,yaw,fields)['mean_abs_deg'],np.linalg.norm(out-p,axis=1).max())
    with dst.open('xb') as f:
        np.savez(f,**d)

if __name__=='__main__':
    run(*map(Path,sys.argv[1:5]),*map(float,sys.argv[5:]))
