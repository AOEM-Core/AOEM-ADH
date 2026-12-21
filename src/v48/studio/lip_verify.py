"""Independent OBJ lip check using a second vertical-plane intersection method."""
import numpy as np
from pathlib import Path
import sys
from lip_section import target

def assess(app,guarded=False):
    obj=(app/'candidate.obj').read_text().splitlines()
    v=np.array([r.split()[1:4] for r in obj if r.startswith('v ')],float)
    q=np.array([r.split()[1:5] for r in obj if r.startswith('f ')],int)-1
    f=q[:,[0,1,2,0,2,3]].reshape(-1,3)
    m=np.fromfile(app/'regions.bin','u1',offset=32)
    goal,s=target(app)
    if guarded:
        v=np.fromfile(app/'contacts.raw','<f4').reshape(26,2,len(v),3)[0,1].astype(float)
    banks=[v[f[((m[f]&bit)>0).all(1)]] for bit in (8,16)]
    def intersect(bank,x):
        # Each triangle gives an affine height segment in depth.
        a=bank
        b=np.roll(a,-1,axis=1)
        i,j=np.nonzero((a[:,:,0]<=x)!=(b[:,:,0]<=x))
        p=a[i,j]
        d=b[i,j]-p
        yz=(p[:,1:]+d[:,1:]*((x-p[:,0])/d[:,0])[:,None]).reshape(-1,2,2)
        return yz[np.abs(yz[:,0,1]-yz[:,1,1])>1e-9]
    def height(edges,z,sign):
        a,b=edges.transpose(1,0,2)
        t=(z[:,None]-a[:,1])/(b-a)[:,1]
        h=sign*(a[:,0]+t*(b-a)[:,0])
        h[(t< -1e-8)|(t>1+1e-8)]=np.inf
        return sign*h.min(1)
    rows=[]
    for x in np.arange(-25.9375,26,.125):
        u,l=[intersect(bank,x) for bank in banks]
        # A piecewise linear distance takes its minimum at a segment endpoint.
        z=np.r_[u[:,:,1].ravel(),l[:,:,1].ravel()]
        top,bot=height(u,z,1),height(l,z,-1)
        gap=top-bot
        i=gap.argmin()
        if not np.isfinite(gap[i]):raise ValueError(x)
        rows.append((x,gap[i],abs((top[i]+bot[i])/2-goal(x))*s))
    x,g,e=np.array(rows).T
    print(app,'sections',len(x),'minimum gap',round(g.min(),5),'negative',sum(g<0))
    for group in [abs(x)<14,abs(x)>=14,abs(x)<26]:
        print(group.sum(),'MAE P95 max',np.round([e[group].mean(),np.percentile(e[group],95),e[group].max()],4))

if __name__=='__main__':
    for path in sys.argv[1:]:
        if path!='--guarded':assess(Path(path),'--guarded' in sys.argv)
