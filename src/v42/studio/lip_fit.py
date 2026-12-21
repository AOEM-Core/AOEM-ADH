"""Neutral lip seam study after registered front and profile review."""
from pathlib import Path
import json, sys
import numpy as np

from lip_section import sections,read,target
from scipy.sparse import coo_matrix,eye
from scipy.sparse.linalg import spsolve

def solve(app,v,mask,faces):
    goal,_=target(app)
    banks=read(app)[1]
    samples=list(sections(v,banks))
    x,y,z=v.T
    active=((mask&1)>0)&(abs(x)<16)&(y<-77)&(y>-112)&(z>28.5)&(abs(x)>3.1)
    ids=np.array([r[4] for r in samples])
    coeff=np.array([r[5] for r in samples])
    def matrix(weights):
        return coo_matrix((weights.ravel(),(np.repeat(np.arange(len(ids)),6),ids.ravel())),
                          shape=(len(ids),len(v))).tocsr()[:,active]
    mid=matrix(coeff)
    gap=matrix(coeff*np.array([2,2,2,-2,-2,-2]))
    desired=np.array([goal(r[0])-r[2] for r in samples])
    i,j=faces.ravel(),np.roll(faces,-1,axis=1).ravel()
    edge=np.flatnonzero(active[i]|active[j])
    i,j=i[edge],j[edge]
    k=np.arange(len(i))
    L=coo_matrix((np.tile([1.,-1.],len(i)),(np.repeat(k,2),np.stack([i,j],axis=1).ravel())),shape=(len(i),len(v))).tocsr()[:,active]
    # Control actual surface gradients, including almost collinear rim triangles.
    # Edge-only smoothing can introduce a fold across their short altitude.
    f=faces[active[faces].any(axis=1)]
    a,b,c=v[f].transpose(1,0,2)
    normal=np.cross(b-a,c-a)
    grad=np.cross(normal[:,None,:],np.stack([c-b,a-c,b-a],axis=1))
    grad/=np.maximum(1e-12,(normal**2).sum(1))[:,None,None]
    G=coo_matrix((grad.transpose(0,2,1).ravel(),
                  (np.repeat(np.arange(3*len(f)),3),np.repeat(f,3,axis=0).ravel())),
                 shape=(3*len(f),len(v))).tocsr()[:,active]
    # Fit both banks simultaneously. Resist differential motion across the slit.
    system=.18*eye(active.sum(),format="csc")+.15*(L.T@L)+1.5*(G.T@G)
    system+=1.8*mid.T@mid+18*(gap.T@gap)
    result=np.zeros_like(v)
    # Reduce motion at the back of the lower rim, where sliding over teeth
    # can otherwise produce a discontinuity at an intermediate jaw angle.
    from scipy.sparse import diags
    cost=((mask&16)!=0)*np.clip((30.3-z)/1.3,0,1)**2*16
    system+=diags(cost[active])
    # Add the current worst ray of each violating section, then re-solve.
    # A different depth may become the limiting ray once either bank moves.
    from scipy.optimize import minimize,LinearConstraint
    rhs=1.8*mid.T@desired
    sol=spsolve(system,rhs)
    # Whiten the strictly convex quadratic to condition skinny triangle terms.
    R=np.linalg.cholesky(system.toarray())
    inverse=np.linalg.inv(R.T)
    origin=sol.copy()
    constraints=[]
    bounds=[]
    for _ in range(10):
        result[active,1]=sol
        trial=list(sections(v+result,banks))
        deficit=np.array([max(.02,.5*p[3])-q[3] for p,q in zip(samples,trial)])
        if deficit.max()<1e-6:break
        ids=np.array([r[4] for r in trial])
        coeff=np.array([r[5] for r in trial])
        rows=matrix(coeff*np.array([2,2,2,-2,-2,-2])).toarray()[deficit>0]
        constraints.extend(rows)
        bounds.extend(rows@sol+deficit[deficit>0])
        M=np.array(constraints)
        A=M@inverse
        lower=np.array(bounds)-M@origin
        opt=minimize(lambda d:(.5*d@d,d),np.zeros_like(sol),jac=True,
                     constraints=[LinearConstraint(A,lower,np.inf)],
                     method='SLSQP',options={'ftol':1e-10,'maxiter':300})
        if not opt.success:raise ValueError(opt.message)
        sol=origin+inverse@opt.x
    else:raise RuntimeError("clearance did not converge")
    return result

def main(old,out,scale):
    if not 0<=scale<=1 or (old/'app').resolve()==out.resolve():
        raise ValueError("Use an independent output folder and a weight in [0,1]")
    fit=np.load(old/'fit.npz')
    v=fit['after']
    mask=np.fromfile(old/'app/regions.bin','u1',offset=32)
    delta=scale*solve(old/'app',v,mask,fit["faces"])
    after=v+delta
    if not np.isfinite(after).all():raise ValueError('non-finite solution')
    doc=json.loads((old/'app/Characters/candidate.ya14').read_text())
    assert [row[0] for row in doc['Offsets']]==list(range(len(v)))
    for row,d in zip(doc['Offsets'],after-v):
        row[1:]=(np.asarray(row[1:])+d).tolist()
    print('component range and affected vertices',delta.min(),delta.max(),np.count_nonzero(np.any(delta,axis=1)))
    np.savez(out/'fit.npz',before=fit['before'],after=after,source=v,faces=fit['faces'])
    (out/'Characters/candidate.ya14').write_text(json.dumps(doc))

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),float(sys.argv[3]))
