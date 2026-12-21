from pathlib import Path
import sys,numpy as np
from collections import defaultdict,Counter
dest=Path(sys.argv[-1])
a=np.load(dest.parent/'v68/patch.npz')
p,Q=a['fit'],a['q']
def edge(i,j):return tuple(sorted((int(i),int(j))))
def border(mask):
    faces=Q[mask]
    C=Counter(edge(i,j) for i,j in zip(faces.ravel(),np.roll(faces,1,1).ravel()))
    return [e for e,n in C.items() if n==1]

def ring(mask):
    E=border(mask)
    adj=defaultdict(list)
    for i,j in E:adj[i].append(j);adj[j].append(i)
    assert all(len(x)==2 for x in adj.values())
    start=min(adj,key=lambda i:abs(p[i,0])-p[i,2])
    v=[start,max(adj[start],key=lambda i:p[i,0])]
    while len(v)<len(adj):
        v.append(next(i for i in adj[v[-1]] if i!=v[-2]))
    assert len(set(v))==len(v) and v[0] in adj[v[-1]]
    return np.array(v)
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
def cap(y,back=0,penalty=8):
    E=np.unique(np.sort(np.column_stack([Q.ravel(),np.roll(Q,1,1).ravel()]),1),axis=0)
    x,h,z=p.T
    dev=h-y+back*(z-30)/280
    E=E[np.max(abs(dev[E]),axis=1)<31]
    start=min(set(E.ravel()),key=lambda i:abs(x[i])+abs(dev[i])-z[i])
    end=min(set(E.ravel()),key=lambda i:abs(x[i])+abs(dev[i])+z[i])
    loop=[]
    for sign in (1,-1):
        i,j=E[(np.min(sign*x[E],axis=1)>-4)|np.isin(E,[start,end]).any(1)].T
        L=np.linalg.norm(p[i]-p[j],axis=1)
        cost=L*(1+((dev[i]+dev[j])/36)**2)+penalty*(dev[i]-dev[j])**2/L
        M=csr_matrix((cost,(i,j)),shape=(len(x),len(x)))
        dist,pre=dijkstra(M,directed=False,indices=end,return_predecessors=True)
        k=start;path=[]
        while k!=end:
            assert k>=0
            path.append(k)
            k=pre[k]
        path.append(end)
        loop.extend(path[:-1] if sign==1 else path[:0:-1])
    assert len(set(loop))==len(loop)
    idx=defaultdict(list)
    barrier={edge(i,j) for i,j in zip(loop,np.roll(loop,1))}
    for n,row in enumerate(Q):
        for i,j in zip(row,np.roll(row,1)):
            idx[edge(i,j)].append(n)
    visited=set()
    todo=[p[Q,1].mean(1).argmax()]
    while todo:
        i=todo.pop()
        if i in visited:continue
        visited.add(i)
        for l,k in zip(Q[i],np.roll(Q[i],1)):
            if edge(l,k) not in barrier:todo.extend(idx[edge(l,k)])
    mask=np.isin(np.arange(len(Q)),list(visited))
    assert set(border(mask))==barrier
    return np.array(loop),mask

def walk(P):
    edgefaces=defaultdict(list)
    for row in Q:
        for i,j in zip(row,np.roll(row,1)):
            edgefaces[edge(i,j)].append(row)
    active=mask.copy()
    blocked=set(Q[active].ravel())-set(b)
    rows=[P]
    for it in range(60):
        new=[]
        for i,j in zip(P,P[1:]):
            nextrows=[row for row in edgefaces[edge(i,j)] if not blocked.intersection(row)]
            if len(nextrows)!=1:return np.array(rows)
            row=nextrows[0]
            u=row[(list(row).index(i)+2)%4]
            t=row[(list(row).index(j)+2)%4]
            if new and new[-1]!=t:return np.array(rows)
            if not new:new.append(t)
            new.append(u)
        if len(set(new))!=len(new):return np.array(rows)
        blocked.update(P)
        P=np.array(new)
        rows.append(P)
    return np.array(rows)
from scipy.interpolate import RBFInterpolator
from scipy.ndimage import gaussian_filter1d
b,mask=cap(42)
assert len(b)==124
center=np.array([-1.,43.,-114.])
scale=np.array([122.,140.,147.])
def unit(x):return x/np.linalg.norm(x,axis=-1,keepdims=True)
def norm(p):return np.linalg.norm(p,axis=-1)
sample=np.unique(Q[mask])
sr=(p[sample]-center)/scale
surface=RBFInterpolator(unit(sr),norm(sr),smoothing=.00045,kernel='cubic',neighbors=40)
def project(dir):
    u=unit(dir)
    return center+scale*u*surface(u)[:,None]
def angles(x):
    u=unit((x-center)/scale)
    return np.arctan2(u[:,0],u[:,2]),np.arcsin(u[:,1])
def sphere(az,el):
    az,el=np.broadcast_arrays(az,el)
    return np.stack([np.sin(az)*np.cos(el),np.sin(el),np.cos(az)*np.cos(el)],-1)
def lerp(x,y,t):return (1-t)*x+t*y
def circle(x,k=1):
    return gaussian_filter1d(x,k,axis=0,mode='wrap')
P=list(p)
S=[]
def add(m):
    first=len(P)
    P.extend(m)
    return np.arange(first,len(P))
def face(*indices):S.append(indices)
def join(A,B):
    for l in range(len(A)):face(A[l-1],A[l],B[l],B[l-1])
# Positive azimuth runs from the nose toward positive x.
# Build crown from a 12 x 14 equiangular quadrilateral grid.
cols,rows=12,14
grid=np.stack(np.meshgrid(np.tan(np.linspace(-.87,.87,cols+1)),np.tan(np.linspace(.80,-.80,rows+1))),-1)
capgrid=add(project(np.c_[grid.reshape(-1,2)[:,0],np.ones(grid.size//2),grid.reshape(-1,2)[:,1]])).reshape(rows+1,cols+1)
for i in range(rows):
    for j in range(cols):face(capgrid[i,j],capgrid[i,j+1],capgrid[i+1,j+1],capgrid[i+1,j])
top=np.roll(np.r_[capgrid[0,:-1],capgrid[:-1,-1],capgrid[-1,:0:-1],capgrid[:0:-1,0]],-cols//2)
tz,te=angles(np.array(P)[top]);tz=np.unwrap(tz)
# Keep denser temple detail. Only a regular strip or a three-edge quad
# transition is allowed. Each reduction has two interior degree-three nodes.
left=[3]*6+[3,3,1,3,3,1,3,3,1,3]+[1,3]*5
steps=np.array(left+left[::-1])
assert steps.sum()==len(b) and len(steps)==len(top)
idx=steps.cumsum()-steps
# First ease the jagged temple boundary through a thin collar.
u=unit((p[b]-center)/scale)
base=circle(u,1.55)
base[:,1]+=.062-.027*np.clip((p[b,2]+6)/25,0,1)
collar=add(project(base))
for k in range(len(b)):
    if not 42<k<=82:face(b[k-1],b[k],collar[k],collar[k-1])
bz,be=angles(np.array(P)[collar])
bz=np.unwrap(bz)
az=lerp(bz[idx],tz,.33)
el=circle(be[idx],1.4)+.13
A=add(project(sphere(az,el)))
for l,(k,step) in enumerate(zip(idx,steps)):
    if 16<=l<36:continue
    a0,a1=A[l],A[(l+1)%len(A)]
    j=(k+step)%len(b)
    if step==1:
        face(collar[k],collar[j],a1,a0)
        continue
    pts=np.array(P)
    loc=pts[collar[k+1:k+3]]
    guide=pts[[a0,a1]]
    inside=lerp(loc,lerp(guide,guide.mean(0),.6),.40)
    h1,h2=add(project((inside-center)/scale))
    face(collar[k],collar[k+1],h1,a0)
    face(collar[k+1],collar[k+2],h2,h1)
    face(collar[k+2],collar[j],a1,h2)
    face(h1,h2,a1,a0)

# The retained side strips run from temple to nape; both stay welded.
atlas=walk(b[42:83])[:27]
assert atlas.shape==(27,41)
mask|=np.isin(Q,atlas).all(1)
from scipy.interpolate import RectBivariateSpline
rear=p[atlas]
maps=[RectBivariateSpline(np.arange(27),np.arange(41),axis) for axis in rear.transpose(2,0,1)]
def back(y,x):
    return np.stack([f.ev(y,x) for f in maps],-1)
dy=np.array([-.74,.2,1.38,2.9,4.4,6.,7.8,9.6,11.4,13.2,15,16.8,18.6,20.4,22.2,24.])
lane=[A[17:36]]
for i,y in enumerate(dy):
    x=np.linspace(2,38,19)
    pts=back(y,x)
    if i==0:pts=lerp(np.array(P)[lane[0]],back(.28,x),.51)
    if i==1:pts=lerp(np.array(P)[lane[0]],back(1.35,x),.65)
    row=add(pts)
    for j in range(18):face(lane[-1][j],row[j],row[j+1],lane[-1][j+1])
    lane.append(row)
lane=np.array(lane)
def bridge(dense,coarse,widths):
    assert len(dense)-1==sum(widths) and len(coarse)==len(widths)+1
    i=0
    for j,w in enumerate(widths):
        a0,a1=coarse[j:j+2]
        if w==1:face(dense[i],dense[i+1],a1,a0)
        else:
            pts=np.array(P)
            loc=pts[dense[i+1:i+3]]
            guide=pts[[a0,a1]]
            h1,h2=add(lerp(loc,lerp(guide,guide.mean(0),.64),.42))
            face(dense[i],dense[i+1],h1,a0)
            face(dense[i+1],dense[i+2],h2,h1)
            face(dense[i+2],dense[i+3],a1,h2)
            face(h1,h2,a1,a0)
        i+=w
side=[1,1,1,1,3,1,3,1,3,1,3,1,3,1,3,1]
bridge(np.r_[A[16],collar[42],atlas[:,0]],lane[:,0],side)
bridge(atlas[-1],lane[-1],[3,1,3,1,3,3,1,3,1,3,3,1,3,3,1,3,1,3])
bridge(np.r_[atlas[::-1,-1],collar[82],A[36]],lane[::-1,-1],side[::-1])

for l in range(1,5):
    t=l/5
    B=add(project(sphere(lerp(az,tz,t),lerp(el,te,t))))
    join(A,B)
    A=B
join(A,top)
S=np.array(S)
pts=np.array(P)

from scipy.optimize import minimize
from scipy.spatial import cKDTree
def normal(field):
    C=field[S]
    result=np.zeros_like(field)
    np.add.at(result,S,np.cross(np.roll(C,-1,1)-C,np.roll(C,1,1)-C))
    return result/np.maximum(norm(result)[:,None],1e-12)
N0=normal(pts)
active=np.unique(S[S>=len(p)])
# Use a local tangent plane for optimization; fit heights to a quadratic
# patch of the original surface only after the edge flow has converged.
def tangent(d):
    n=N0[active]
    return d-n*(d*n).sum(1)[:,None]
ref=pts.copy()
nn=unit((ref[S].mean(1)-center)/scale**2)[:,None,:]
def loss(t):
    D=t.reshape(-1,3)
    pts[active]=ref[active]+tangent(D)
    panel=pts[S]
    u=np.roll(panel,1,1)-panel
    v=np.roll(panel,-1,1)-panel
    L=norm(u);H=norm(v)
    cosine=(u*v).sum(2)/L/H
    # Penalize skew and short edges. Avoid an abrupt size change across strips.
    h=np.log(H/14.)
    d=cosine*(1+2*cosine**2)
    du=d[:,:,None]*(v/(L*H)[:,:,None]-u*(cosine/L**2)[:,:,None])
    dv=d[:,:,None]*(u/(L*H)[:,:,None]-v*(cosine/H**2)[:,:,None])
    dv+=v*(.32*h/H**2)[:,:,None]
    deficit=np.minimum(0,(np.cross(v,u)*nn).sum(2)-.38*L*H)
    lam=.03
    du+=lam*deficit[:,:,None]*(np.cross(nn,v)-.38*(H/L)[:,:,None]*u)
    dv+=lam*deficit[:,:,None]*(np.cross(u,nn)-.38*(L/H)[:,:,None]*v)
    g=np.zeros_like(pts)
    np.add.at(g,S,np.roll(du,-1,1)+np.roll(dv,1,1)-du-dv)
    weight=.009
    return .5*((cosine**2+cosine**4+lam*deficit**2+.32*h**2).sum()+weight*(D*D).sum()),(tangent(g[active])+weight*D).ravel()
res=minimize(loss,np.zeros(active.size*3),jac=True,method='L-BFGS-B',options={'maxiter':150})
loss(res.x)
def project_surface(pts):
    g=pts[active]
    N=normal(pts)[active]
    axis=np.eye(3)[np.argmin(abs(N),axis=1)]
    ex=unit(np.cross(axis,N));ey=np.cross(N,ex)
    skin=np.unique(Q[mask])
    D,j=cKDTree(p[skin]).query(g,20)
    x,y,h=np.einsum('nki,nji->jnk',p[skin][j]-g[:,None],np.stack((ex,ey,N),1))
    M=np.stack([x*0+1,x,y,x*x,x*y,y*y],axis=2)
    W=np.exp(-2.8*(D/D[:,-1:])**2)
    solve=np.linalg.solve(M.transpose(0,2,1)@(M*W[:,:,None]),M.transpose(0,2,1)@(W*h)[:,:,None])
    lift=np.clip(solve[:,0,0],-2.,2.)
    pts[active]=g+N*(lift+.235)[:,None]
project_surface(pts)
def quality(pts,S):
    p=pts[S]
    u=np.roll(p,1,1)-p;w=np.roll(p,-1,1)-p
    corners=np.cross(w,u)
    angle=np.degrees(np.arccos(np.clip((u*w).sum(2)/(norm(u)*norm(w)),-1,1)))
    radial=unit((p.mean(1)-center)/scale**2)
    signs=(corners*radial[:,None]).sum(2)
    bad=np.where(signs.min(1)<=0)[0]
    print('angle',np.round(np.percentile(angle,[0,5,50,95,100]),1),'min oriented area',round(signs.min(),2),'folds',len(bad),bad[:20])
    return bad
bad=quality(pts,S)
print("replace",mask.sum(),"with",len(S))
J=np.vstack([Q[~mask],S])
ids,inv=np.unique(J,return_inverse=True)
F=inv.reshape(J.shape)
def boundary(f):
    e=Counter(edge(i,j) for i,j in zip(f.ravel(),np.roll(f,1,1).ravel()))
    return {k:v for k,v in e.items() if v!=2}
assert boundary(J)==boundary(Q)
assert len(ids)-len(F)==len(p)-len(Q)
orient=Counter(zip(J.ravel(),np.roll(J,1,1).ravel()))
assert all(orient[i,j]==orient[j,i]==1 for i,j in zip(S.ravel(),np.roll(S,1,1).ravel()))
assert not len(bad)
np.savez(dest/'coarse.npz',fit=pts[ids],q=F,base=p,baseq=Q,rows=np.searchsorted(ids,a['rows']),ids=ids,count=len(S),mm=a['mm'])
