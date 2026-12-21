"""Compare single anchor solves. Arguments as for coverage.py, first two only."""
import sys,json,time,numpy as np
from pathlib import Path
from scipy.sparse import csr_matrix,csgraph
from scipy.interpolate import RBFInterpolator
root=Path(sys.argv[1]);v=np.load(sys.argv[2])['after']
reg=json.loads((root/'registry.json').read_text())
raw=(root/'YA14.bin').read_bytes();m=int(np.frombuffer(raw,'<i4',2)[1])
q=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
a,b=np.unique(np.stack((q,np.roll(q,-1,1)),2).reshape(-1,2),axis=0).T
z=np.array(reg['zones']);lip=np.fromfile(root/'regions.bin','u1',offset=32)&24
for j,k in [(171,178),(228,235)]:
 i,o=[reg['points'][l]['packed'] for l in (j,k)]
 ok=(z!=3)&((z!=3-z[i]) if z[i] else True)&((lip!=24-lip[i]) if lip[i] else True)
 mask=ok[a]&ok[b]
 A=csr_matrix((np.linalg.norm(v[a]-v[b],axis=1)*mask,(a,b)),shape=(len(v),)*2)
 A.eliminate_zeros()
 d=csgraph.dijkstra(A,indices=i,directed=False,limit=22)
 ids=np.r_[i,np.where((d>0)&(d<18))[0]]
 P=v[ids];G=(A[ids][:,ids].toarray()>0).astype(float);G=np.maximum(G,G.T)
 L=np.diag(G.sum(1))-G;I,J=np.where(G)
 fixed=(d[ids]>=13)|(ids==i);free=~fixed
 edge=P[I]-P[J];delta=np.array([0.,1.,0.])
 U=np.zeros_like(P);U[0]=delta
 def solve(mode):
    if mode=='weighted':
        u=np.maximum(0,1-d[ids]/13)
        return (u*u*(3-2*u))[:,None]*delta
    if mode=='RBF':return RBFInterpolator(P[fixed],U[fixed])(P)
    H=L[free][:,free];Q=P+U
    if mode=='Laplacian':return np.where(fixed[:,None],U,0)+np.eye(len(P))[:,free]@np.linalg.solve(H,-L[free][:,fixed]@U[fixed])
    for _ in range(4):
        S=np.zeros((len(P),3,3))
        np.add.at(S,I,(Q[I]-Q[J])[:,:,None]*edge[:,None,:])
        B,_,C=np.linalg.svd(S);B[:,:,2]*=np.linalg.det(B@C)[:,None];R=B@C
        rhs=np.zeros_like(P);np.add.at(rhs,I,((R[I]+R[J])*.5@edge[:,:,None])[:,:,0])
        Q[free]=np.linalg.solve(H,rhs[free]-L[free][:,fixed]@Q[fixed])
    return Q-P
 for mode in ['weighted','Laplacian','ARAP','RBF']:
    ts=[]
    for _ in range(25):
        start=time.perf_counter();u=solve(mode);ts.append(1000*(time.perf_counter()-start))
    V=np.zeros_like(v);V[ids]=u
    assert np.linalg.norm(V[i]-delta)<1e-6 and np.linalg.norm(V[o])<1e-6
    print(j,mode,'median ms, peak edge strain',round(np.median(ts),4),round(abs(np.linalg.norm(edge+u[I]-u[J],axis=1)/np.linalg.norm(edge,axis=1)-1).max(),4))
