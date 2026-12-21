"""Optimize a shared identity displacement field with fixed boundary values."""
from pathlib import Path
import numpy as np
import sys,csv
from scipy import sparse
from scipy.optimize import minimize

def gradient(v,f):
    # Piecewise linear material gradient on the original triangles.
    a,b,c=v[f].transpose(1,0,2)
    h=np.cross(b-a,c-a)
    area=np.linalg.norm(h,axis=1)
    assert area.min()>1e-10
    g=np.cross(h[:,None,:],np.stack([c-b,a-c,b-a],1))/area[:,None,None]**2
    r=np.arange(3*len(f)).repeat(3)
    return sparse.csr_matrix((g.transpose(0,2,1).ravel(),(r,np.repeat(f,3,axis=0).ravel())),shape=(3*len(f),len(v))),area

def optimize(frames,f,w,mm):
    free=(w>0)&(w<1)
    patch=f[free[f].any(1)]
    ops=[gradient(v,patch) for v in frames]
    A=sparse.vstack([op for op,_ in ops],format='csr')*(2/mm)
    G,area=ops[0]
    lap=G.T@sparse.diags(area.repeat(3))@G
    mass=np.bincount(patch.ravel(),weights=area.repeat(3),minlength=len(w))
    L=sparse.diags(1/np.sqrt(np.maximum(mass,1)))@lap
    At=A.T.tocsr();B=(L.T@L).tocsr()
    def fun(x):
        y=w.copy();y[free]=x
        g=(A@y).reshape(-1,3)
        s=(g*g).sum(1)
        cost=(s+.005)**4
        d=(4*(s+.005)**3)[:,None]*g
        # Projected signed area changes linearly with the Z component.
        gz=g[:,2]
        cost+=24*(gz**2+.002)**4
        d[:,2]+=96*(gz**2+.002)**3*gz
        reg=.003*(B@y)+.0008*(y-w)
        return .5*(cost.sum()/len(ops)+.003*y@(B@y)+.0008*np.sum((y-w)**2)),(At@d.ravel()/len(ops)+reg)[free]
    r=minimize(fun,w[free],jac=True,method='L-BFGS-B',bounds=[(0.,1.)]*free.sum(),options=dict(maxiter=600,ftol=1e-11,gtol=1e-7))
    print(r.message,r.nit,r.fun)
    assert r.success
    result=w.copy();result[free]=r.x
    return result

def main(prev,app,out):
    a=np.load(prev/'sweep.npz')
    w,f,mm=a['weight'],a['f'],float(a['mm'])
    seq=np.fromfile(app/'dense.raw','<f4').reshape(3,101,len(w),3).astype(float)
    assert np.array_equal(seq[0],a['v'])
    new=optimize(seq[0,::25],f,w,mm)
    assert np.array_equal(new[a['core']],w[a['core']]) and not np.any(new[a['hold']])
    assert not np.any(new[w==0])
    np.savez(out/'sweep.npz',**{k:a[k] for k in a.files if k!='weight'},weight=new)
    region=f[(np.ptp(w[f],axis=1)>0)|(np.ptp(new[f],axis=1)>0)]
    def norm(x):
        p,q,r=x[:,region].transpose(2,0,1,3)
        return np.cross(q-p,r-p)
    with (out/'audit.csv').open('w',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow('series version shift min_area max_area min_cos p95_abs_area p95_angle worst_frame triangle'.split())
        for j,v in enumerate(seq):
            n=norm(v);area=np.linalg.norm(n,axis=2)
            for label,field in [(50,w),(51,new)]:
                for step in [.5,1,1.5,2]:
                    m=norm(v+np.outer(field,[0,0,step/mm]))
                    size=np.linalg.norm(m,axis=2)
                    ratio=size/area;cos=(m*n).sum(2)/(size*area)
                    frame,i=np.unravel_index(ratio.argmin(),ratio.shape)
                    row=[j,label,step,ratio.min(),ratio.max(),cos.min(),np.percentile(abs(ratio-1),95),np.degrees(np.arccos(np.clip(np.percentile(cos,5),-1,1))),frame,' '.join(map(str,region[i]))]
                    writer.writerow(row)
                    if step==2:print(row[:3],np.round(row[3:8],4),frame,row[-1])
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
