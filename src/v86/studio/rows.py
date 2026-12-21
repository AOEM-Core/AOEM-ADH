"""Redistribute terminal lid edges along their own arc, with harmonic support."""
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
from pathlib import Path
import sys

def solve(d,gain):
    p=d['world_mm']
    q=d['q']
    dv=np.zeros_like(p)
    fixed=np.zeros(len(p),bool)
    fixed[d['contact']]=True
    for name in ('charts','lower'):
        for grid in d[name]:
            for row,factor in enumerate((1.,.94,.83,.61,.32)):
                ids=grid[row,-9:]
                xyz=p[ids]
                ar=np.r_[0.,np.cumsum(np.linalg.norm(np.diff(xyz,axis=0),axis=1))]
                target=np.linspace(0.,ar[-1],len(ar))
                offset=(target-ar)*gain*factor*np.linspace(0.,1.,len(ar))**.6
                dest=np.column_stack([np.interp(ar+offset,ar,u) for u in xyz.T])
                if fixed[ids[1:-1]].any(): raise ValueError('Overlapping controls')
                dv[ids]=dest-xyz
                fixed[ids]=True
                fixed[grid[:8,-1]]=True
    a,b=q.ravel(),np.roll(q,1,axis=1).ravel()
    L=coo_matrix((np.ones(len(a)),(a,b)),shape=(len(p),)*2).tocsr()
    L=(L+L.T)*.5
    region=np.any(dv!=0,axis=1)
    for _ in range(6): region|=(L@region)>0
    free=np.flatnonzero(region&~fixed)
    W=diags(np.asarray(L.sum(1)).ravel()+.35)-L
    dv[free]=spsolve(W[free][:,free].tocsc(),-(W[free]@dv))
    out=p+dv
    if np.any(dv[d['contact']]) or np.any(dv[d['extra']]): raise ValueError('Lock')
    for name in ('charts','lower'):
        for ids in d[name][:,0,-9:]:
            for points in (p,out):
                edge=np.diff(points[ids],axis=0)
                length=np.linalg.norm(edge,axis=1)
                print(name, np.round(length,3),'CV',round(length.std()/length.mean(),3))
            if np.any(np.diff(abs(out[ids,0]))<=0) or np.any(edge[:,1]<=0):
                raise ValueError('Reversed corner')
    d['fit']=d['fit']+dv/d['mm']
    d['world_mm']=out

if __name__=='__main__':
    with np.load(sys.argv[1],allow_pickle=False) as src: data=dict(src)
    solve(data,float(sys.argv[3]))
    with Path(sys.argv[2]).open('xb') as f: np.savez(f,**data)

