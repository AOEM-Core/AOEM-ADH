"""Fit the new cap along normals with the six locked scalp cameras."""
from pathlib import Path
import sys,json
import numpy as np
from scipy.sparse import coo_matrix,vstack,eye
from scipy.sparse.linalg import spsolve
from check_shape import image_mask,target
dest=Path(sys.argv[-1])
ref=Path(sys.argv[1])
cfg=json.loads((dest.parent/'v24/joint.json').read_text())['views']
src=np.load(dest/'coarse.npz')
P=src['fit'];Q=src['q'];old=src['ids']
var=np.where(old>=len(src['base']))[0]
n=len(var)
mapping=np.full(len(P),-1)
mapping[var]=np.arange(n)
q=Q[-int(src['count']):]
v=P[Q]
N=np.zeros_like(P)
np.add.at(N,Q,np.cross(np.roll(v,-1,1)-v,np.roll(v,1,1)-v))
N/=np.maximum(np.linalg.norm(N,axis=1,keepdims=True),1.e-9)
e=np.unique(np.sort(np.vstack([np.stack([Q.ravel(),np.roll(Q,1,1).ravel()],1),Q[:,[0,2]]]),axis=1),axis=0)
# Penalize changes across each new quad, including the fixed seam.
a,b=mapping[np.stack([q.ravel(),np.roll(q,1,1).ravel()])]
L=coo_matrix((np.r_[np.ones((a>=0).sum()),-np.ones((b>=0).sum())],(np.r_[np.where(a>=0)[0],np.where(b>=0)[0]],np.r_[a[a>=0],b[b>=0]])),shape=(len(a),n)).tocsr()
def samples(U,dU,axis,sign,labels):
    X,Y=U[:,[axis,1-axis]].T
    DX,DY=dU[:,[axis,1-axis]].T
    i,j=e.T
    start=np.ceil(np.minimum(Y[i],Y[j])).astype(int).clip(0,504)
    stop=np.ceil(np.maximum(Y[i],Y[j])).astype(int).clip(0,504)
    count=stop-start
    k=np.repeat(np.arange(len(i)),count)
    r=start[k]+np.arange(len(k))-(count.cumsum()-count)[k]
    i=i[k];j=j[k]
    slope=(X[j]-X[i])/(Y[j]-Y[i])
    x=X[i]+slope*(r-Y[i])
    peak=np.full(504,-np.inf)
    np.maximum.at(peak,r,x*sign)
    best=np.full(504,-1)
    hit=x*sign==peak[r]
    best[r[hit]]=np.flatnonzero(hit)
    pick=best[labels[:,0].astype(int)]
    i=i[pick];j=j[pick]
    t=(labels[:,0]-Y[i])/(Y[j]-Y[i])
    g=slope[pick]
    fac=np.c_[(1-t)*(DX[i]-g*DY[i]),t*(DX[j]-g*DY[j])]
    col=mapping[np.c_[i,j]]
    ok=col>=0
    J=coo_matrix((fac[ok],(np.where(ok)[0],col[ok])),shape=(len(i),n)).tocsr()
    return J,labels[:,1]-x[pick],1/np.sqrt(1+g*g)
cases=[]
for name,view in cfg.items():
    if not name.startswith('07_'):continue
    cx,cy,s,yaw=view['camera'];s/=90.
    angle=np.deg2rad(yaw)
    R=s*np.array([[np.cos(angle),0,np.sin(angle)],[0,-1,0]]).T
    curve=np.array(view['curve'])
    # Legacy horizontal measurements and the superior contour near the crown.
    mask=image_mask(next(ref.glob('*/'+name+'*.png')),True)
    apex=np.nonzero(mask.any(axis=1))[0][0]
    mid=int(np.round(np.mean(np.nonzero(mask[apex])[0])))
    cols=np.arange(mid-65,mid+66)
    cases.append((R,np.array([cx,cy]),curve,np.c_[cols,target(mask.T,cols)[:,0]]))
def solve():
    offset=np.zeros(n)
    for it in range(7):
        J=[];d=[];w=[]
        pts=P.copy();pts[var]+=offset[:,None]*N[var]
        for R,C,h,top in cases:
            U=pts@R+C;G=N@R
            for axis,sign,boundary in [(0,-1,h[h[:,1]==-1][:,[0,2]]),(0,1,h[h[:,1]==1][:,[0,2]]),(1,-1,top)]:
                B,r,t=samples(U,G,axis,sign,boundary)
                J.append(B);d.append(r);w.append(t)
        J=vstack(J).tocsr();d=np.concatenate(d);w=np.concatenate(w)
        weights=w**2/np.sqrt(1.+(d*w/.8)**2)
        At=J.T@coo_matrix((weights,(np.arange(len(d)),np.arange(len(d)))),shape=(len(d),len(d))).tocsr()
        H=At@J+1.8*eye(n)+1.1*L.T@L
        raw=spsolve(H.tocsc(),At@(d+J@offset))
        offset=.25*offset+.75*np.clip(raw,-1.45,1.45)
    return offset
offset=solve()
fit=P.copy();fit[var]+=offset[:,None]*N[var]
print('normal displacement percentiles',np.percentile(offset,[0,5,50,95,100]))
np.savez(dest/'patch.npz',**{**dict(src), 'fit':fit,'delta':offset})
