"""Redistribute the upper lid grid over a fixed, evaluated subdivision surface."""
from pathlib import Path
from collections import defaultdict
import sys
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import map_coordinates,gaussian_filter1d

source,dest=map(Path,sys.argv[1:3])
orig=np.load(source,allow_pickle=False)
p=orig['world_mm']
wire=orig['cage'].reshape(-1,4,2)
adj=defaultdict(set)
for i,j in wire[:,[0,-1],[0,1]]:
    adj[i].add(j);adj[j].add(i)
def grid(start,up,width,rows):
    def walk(i,j,n):
        seq=[i,j]
        for _ in range(n-1):
            cand=adj[j]-{i}-{k for k in adj[j] if adj[i].intersection(adj[k])-{j}}
            if len(cand)!=1:break
            i,j=j,cand.pop()
            seq.append(j)
        return seq
    x=walk(start,up,rows)
    R=[]
    for y,i in enumerate(x):
        pair=x[y-1] if y else up
        near=[k for k in adj[i] if k!=pair and adj[k].intersection(adj[pair])-{i}]
        if len(near)!=2: break
        j,k=sorted(near,key=lambda t:abs(p[t,0]))
        a,b=walk(i,j,width),walk(i,k,width)
        R.append((a,b))
    return R

# Each face is a 4x4 subgrid. The first row is recovered using the cage
# paths, the remaining rows follow opposite edges of the evaluated quads.
def chart(start,up):
    paths=grid(start,up,10,13)
    coarse=np.array([a[9:0:-1]+b[:10] for a,b in paths])
    assert coarse.shape==(14,19)
    spans={}
    for row in wire:
        i,j=row[0,0],row[-1,1]
        spans[i,j]=row[:,0]
        spans[j,i]=row[::-1,1]
    def expand(u):
        return np.r_[np.concatenate([spans[i,j] for i,j in zip(u,u[1:])]),u[-1]]
    fine=np.array([expand(u) for u in coarse])
    M=np.empty((53,73),dtype=int)
    M[::4]=fine
    M[:,0]=expand(coarse[:,0])
    for i in range(52):
        for j in range(72):
            z=corner[M[i,j],M[i+1,j],M[i,j+1]]
            if (i+1)%4==0:assert M[i+1,j+1]==z
            M[i+1,j+1]=z
    assert np.array_equal(M[::4,::4],coarse)
    assert len(np.unique(M))==M.size
    return M
corner={}
for a,b,c,d in orig['q'].tolist():
    for a,b,c,d in ((a,b,c,d),(b,c,d,a),(c,d,a,b),(d,a,b,c)):
        corner[a,b,d]=corner[a,d,b]=c
def smooth(t):
    t=np.clip(t,0,1)
    return t*t*(3-2*t)
def field_adjust(S):
    from scipy.sparse import coo_matrix,diags,eye,vstack
    from scipy.sparse.linalg import spsolve
    from scipy.interpolate import RegularGridInterpolator
    from directions import sample
    ref=sample(sys.argv[7])
    # Optimize both projected edge families, comparing tangents at the
    # same normalized position regardless of the number of grid lines.
    V,U=np.indices(S.shape[:2],dtype=float)
    J=np.arange(U.size).reshape(U.shape)
    def diff(axis,k):
        ids=np.lib.stride_tricks.sliding_window_view(J,k+1,axis=axis).reshape(-1,k+1)
        n=len(ids)
        coeff=([-1,1] if k==1 else [1,-2,1])
        return coo_matrix((np.tile(coeff,n),(np.repeat(np.arange(n),k+1),ids.ravel())),shape=(n,J.size)).tocsr()
    # Convert front coordinates to a frame increasing toward each temple.
    P=S[:,:,:2].copy()
    P[:,:,0]*=np.sign(S[0,36,0])
    lim=P[0,[11,64],0]
    width=lim[1]-lim[0]
    a,b=np.gradient(P,axis=(0,1))
    free=(U>7)&(U<66)&(V>0)&(V<52)
    free&=~((V<12)&((U<15)|(U>58)))
    ix=np.where(free.ravel())[0]
    D=eye(J.size,format='csr')[:,ix]
    d1,d2=diff(0,1),diff(1,1)
    from scipy.sparse import hstack
    dx,dy=[hstack([diags(a[:,:,k].ravel())@D,diags(b[:,:,k].ravel())@D]).tocsr() for k in (0,1)]
    px,py=P.reshape(-1,2).T
    B=[];E=[]
    for axis,mat in enumerate((d2,d1)):
        axis=1-axis
        points=.5*(np.take(P,np.arange(P.shape[axis]-1),axis=axis)+np.take(P,np.arange(1,P.shape[axis]),axis=axis))
        xx,yy=points.reshape(-1,2).T
        X=(xx-lim[0])/width
        Y=(yy-P[0,36,1])/width
        field=RegularGridInterpolator(([.16,.30,.46,.60],[.15,.32,.50,.68,.85]),ref[1-axis])
        t=field(np.c_[Y.clip(.16,.60),X.clip(.15,.85)])
        w=smooth((.84-Y)/.41)*smooth((X+.04)/.28)*smooth((1.09-X)/.27)
        w*=smooth((Y-.025)/.14) if axis else .58+.42*smooth(Y/.2)
        w*=(2.6 if axis else 3.45)
        w/=np.maximum(.24,np.hypot(mat@px,mat@py))
        da,db=(dy,dx) if axis else (dx,dy)
        pa,pb=(py,px) if axis else (px,py)
        B.append(diags(w)@(mat@da-diags(t)@mat@db))
        E.append(-w*(mat@pa-t*(mat@pb)))
    reg=vstack([.035*D,.26*d1@D,.26*d2@D,5.5*diff(0,2)@D,4.1*diff(1,2)@D])
    # Penalize a sudden turn at the fixed join to the brow.
    reg=vstack([reg,1.75*D[np.where(V.ravel()==51)[0]]])
    from scipy.sparse import block_diag
    M=vstack([*B,block_diag([reg,reg])]).tocsr()
    f=np.r_[*E,np.zeros(2*reg.shape[0])]
    sol=spsolve((M.T@M).tocsc(),M.T@f)
    v,u=[(D@z).reshape(V.shape) for z in np.split(sol,2)]
    rate=1.
    while rate>.04:
        a=V+rate*v;b=U+rate*u
        jac=np.gradient(a,axis=0)*np.gradient(b,axis=1)-np.gradient(a,axis=1)*np.gradient(b,axis=0)
        if jac.min()>.47 and np.max(abs(a-V))<3.4:break
        rate*=.89
    print('flow',rate,'min jac',jac.min(),'range',np.max(abs(b-U)),np.max(abs(a-V)))
    return a,b
def redistribute(S):
    h=S[:,:,1]
    t=np.arange(73)/4.-9.
    mid=h[0,36]
    # Support loops inherit the rim tangent. Progressively unfurl into a
    # single arch, retaining the original canthi and the brow boundary.
    levels=np.array([0,1.,2.05,3.55,5.35,7.15,8.95,10.85,12.7,14.65,16.8,19,22,25])
    arch=np.array([-1.5,-1.30,-.95,-.52,.10,.75,1.45,2.15,2.92,3.67,4.,4.2,4.1,3.7])
    targets=mid+levels[:,None]-arch[:,None]*((t-.45)/5.8)**2
    x=np.arange(53)
    rows=np.zeros((14,73))
    for j in range(73):
        rows[:,j]=np.interp(targets[:,j],np.maximum.accumulate(h[:,j]),x)
    k=np.arange(14)[:,None]
    w=smooth((13-k)/4)*smooth((t+7.5)/4.4)*smooth((8.9-t)/4.3)
    delta=w*(rows-4*k)
    delta=gaussian_filter1d(delta,2.35,axis=1)
    delta[0]=delta[-1]=0
    delta*=smooth((9-abs(t))/1.8)
    delta*=smooth((t+6.5+1.2*smooth((k-2)/4))/2.6)*smooth((7.25-t+1.2*smooth((k-2)/4))/2.65)
    dz=4*k+delta
    for j in range(1,14):dz[j]=np.maximum(dz[j],dz[j-1]+1.44)
    for j in range(12,-1,-1):dz[j]=np.minimum(dz[j],dz[j+1]-1.44)
    dz[0]=0;dz[-1]=52
    v=PchipInterpolator(np.arange(14)*4,dz,axis=0)(x)
    u=np.broadcast_to(np.arange(73),v.shape)
    print('step',np.percentile(np.diff(v,axis=0),[0,5,95,100]))
    # Surface-constrained line fairing. Vary parameters along meridians,
    # never interpolate a chord through the eye. Hold patch boundaries fixed.
    from scipy.optimize import minimize
    from scipy.interpolate import CubicSpline
    flat=smooth((t+6.4)/2.6)*smooth((7.1-t)/2.3)
    focus=flat[None,:]*smooth((12-x[:,None]/4)/4)*smooth(x[:,None]/4)
    target_y=PchipInterpolator(np.arange(14)*4,targets)(x)
    target_y-=.40*np.exp(-((t+3.6)/1.9)**2)*np.sin(np.clip(x[:,None]/36,0,1)*np.pi)
    base=v.copy()
    poly=CubicSpline(x,S,axis=0).c
    def fair(xi):
        t=base.copy()
        t[free]+=xi
        k=np.clip(np.floor(t).astype(int),0,len(x)-2)
        f=(t-k)[:,:,None]
        a,b,c,d=poly[:,k,u]
        P=((a*f+b)*f+c)*f+d
        D=(3*a*f+2*b)*f+c
        # Fair rows in projection and lightly regularise vertical tangents.
        weight=np.array([.45,1.,.18])
        U=np.diff(P,2,axis=1)
        Z=np.diff(P,2,axis=0)
        du=U*weight*360.
        dz=Z*weight*26.
        cost=(U*du).sum()+(Z*dz).sum()
        G=np.zeros_like(P)
        G[:,:-2]+=du;G[:,1:-1]-=du*2;G[:,2:]+=du
        G[:-2]+=dz;G[1:-1]-=dz*2;G[2:]+=dz
        res=P[:,:,1]-target_y
        force=.46*focus*res
        cost+=(force*res).sum()
        G[:,:,1]+=force
        g=(G*D).sum(2)
        grad=np.diff(t,axis=0)
        bound=grad-np.clip(grad,.32,2.4)
        dg=bound*120.+.08*(grad-1)
        cost+=120.*(bound*bound).sum()+.08*((grad-1)**2).sum()
        g[1:]+=dg;g[:-1]-=dg
        return .5*(cost+.075*xi.dot(xi)),g[free]+.075*xi
    free=np.ones_like(v,dtype=bool)
    free[[0,-1]]=False
    free[:,[0,-1]]=False
    free[:10,:12]=False
    free[:9,-10:]=False
    xi=minimize(fair,np.zeros(free.sum()),jac=True,method='L-BFGS-B',
        bounds=[(-4.,4.)]*free.sum(),options={'maxiter':160,'ftol':1e-9}).x
    v[free]+=xi
    assert np.diff(v,axis=0).min()>.2
    result=np.stack([map_coordinates(S[:,:,i],[v,u],order=3,mode='nearest') for i in range(3)],axis=2)
    result[abs(v-x[:,None])<1e-6]=S[abs(v-x[:,None])<1e-6]
    a,b=field_adjust(result)
    remap=map_coordinates(v,[a,b],order=3,mode='nearest')
    adjusted=np.stack([map_coordinates(S[:,:,i],[remap,b],order=3,mode='nearest') for i in range(3)],axis=2)
    affected=(abs(remap-x[:,None])+abs(b-u))>1.e-6
    return np.where(affected[:,:,None],adjusted,S)
charts=np.array([chart(*seed) for seed in np.array(sys.argv[3:7],dtype=int).reshape(2,2)])
new=p.copy()
for mesh in charts:
    new[mesh]=redistribute(p[mesh])

rim=charts[:,0,:].ravel()
assert np.array_equal(new[rim],p[rim])
assert np.array_equal(new[orig['extra']],p[orig['extra']])
moved=np.any(new!=p,axis=1)
fit=orig['fit'].copy()
fit[moved]+=(new[moved]-p[moved])/float(orig['mm'])
print('moved',moved.sum(),'max mm',np.linalg.norm(new-p,axis=1).max())
if dest.exists():raise FileExistsError(dest)
np.savez(dest,**{**dict(orig), 'fit':fit,'world_mm':new,'rim_ids':rim,'charts':charts})
