"""Correct opposite-facing sheet crossings using projected overlap constraints.
Inputs are a Studio fit directory, local paired crossing triangles, new output directory.
Use only for two sheets ordered along local Z. Recheck topology separately.
"""
import numpy as np
from scipy.sparse import csr_matrix,diags
from scipy.sparse.csgraph import dijkstra
from scipy.optimize import minimize
from pathlib import Path
import sys,json

def cross(a,b):
    return a[...,0]*b[...,1]-a[...,1]*b[...,0]

def constraints(v,front,back):
    x=v[front,:2];y=v[back,:2]
    i,j=np.where(((x.min(1)[:,None]<=y.max(1))&(x.max(1)[:,None]>=y.min(1))).all(2))
    x=x[i];y=y[j]
    p=x[:,:,None];q=y[:,None,:]
    u=np.roll(p,-1,1)-p;w=np.roll(q,-1,2)-q
    denom=cross(u,w)
    denom[abs(denom)<1e-10]=np.nan
    t=cross(q-p,w)/denom;s=cross(q-p,u)/denom
    points=np.concatenate([x,y,(p+u*t[...,None]).reshape(len(x),9,2)],1)
    ok=np.concatenate([np.ones((len(x),6),bool),((t>=0)&(t<=1)&(s>=0)&(s<=1)).reshape(len(x),9)],1)
    def bary(m):
        a=m[:,0:1];b=m[:,1:2]-a;c=m[:,2:3]-a
        f=cross(points-a,c)/cross(b,c)
        g=cross(b,points-a)/cross(b,c)
        return np.stack([1-f-g,f,g],-1)
    A,B=bary(x),bary(y)
    k,l=np.where(ok&(A>=-1e-7).all(2)&(B>=-1e-7).all(2))
    indices=np.hstack([front[i[k]],back[j[k]]])
    values=np.hstack([A[k,l],-B[k,l]])
    return csr_matrix((values.ravel(),(np.arange(len(k)).repeat(6),indices.ravel())),shape=(len(k),len(v)))

def separate(src,crossings,dst):
    asset=np.load(src/'fit.npz')
    v=asset['after'].copy();faces=asset['faces']
    e=np.unique(np.sort(np.stack([faces,np.roll(faces,1,1)],2).reshape(-1,2)),axis=0)
    i,j=e.T
    length=np.linalg.norm(v[i]-v[j],axis=1)
    graph=csr_matrix((length,(i,j)),shape=(len(v),len(v)))
    seed=np.load(crossings).reshape(-1,3)
    def normal(f):
        a,b,c=v[f].transpose(1,0,2)
        return cross(b-a,c-a)
    def distance(sign):
        start=np.unique(seed[normal(seed)*sign>0])
        return dijkstra(graph,directed=False,indices=start,min_only=True,limit=22)
    f,b=distance(1),distance(-1)
    def patches(a,b,sgn):
        mask=(a<11)&(a<b)
        return faces[mask[faces].all(1)&(normal(faces)*sgn>1e-7)]
    C=constraints(v,patches(f,b,1),patches(b,f,-1))
    gap=C@v[:,2]
    use=gap<1.5
    ids=np.flatnonzero(np.minimum(f,b)<19)
    rhs=.6-gap[use];A=C[use][:,ids]
    W=csr_matrix((1/np.maximum(length,.1),(i,j)),shape=graph.shape)
    W=W+W.T
    L=(diags(W.sum(1).A1)-W)[:,ids]
    H=(L.T@L+diags(np.full(len(ids),.024))).tocsr()
    def objective(x):
        error=np.maximum(0,rhs-A@x)
        grad=H@x
        return .5*(x@grad+200*(error@error)),grad-200*(A.T@error)
    result=minimize(objective,np.zeros(len(ids)),method='L-BFGS-B',jac=True,
                    options=dict(maxiter=2000,ftol=1e-11))
    if not result.success:raise RuntimeError(result.message)
    v[ids,2]+=result.x
    new=C@v[:,2]
    print('sample count',len(gap),'min gap',gap.min(),new.min(),'peak correction',abs(result.x).max())
    if new.min()<.3:raise ValueError('insufficient clearance')
    dst.mkdir(exist_ok=False)
    doc=json.loads((src/'candidate.ya14').read_text())
    doc['Offsets']=[[i,*d] for i,d in enumerate(v-asset['before']) if np.linalg.norm(d)>1e-6]
    (dst/'candidate.ya14').write_text(json.dumps(doc,separators=(',',':')))
    np.savez(dst/'fit.npz',before=asset['before'],after=v,faces=faces)

if __name__=='__main__':
    separate(*map(Path,sys.argv[1:]))
