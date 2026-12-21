from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
prev=np.load(trial.parent/'v59/study.npz')
seq=prev['after']
rings=list(strips(root))
def front(seg,y):
    a,b=seg.transpose(1,0,2)
    take=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[take],b[take]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))
from scipy.sparse import coo_matrix,vstack
from scipy.optimize import minimize
from scipy.interpolate import PchipInterpolator
def ease(x):
    x=np.clip(x,0,1)
    return x*x*(3-2*x)
outer=np.zeros(n,bool)
outer[F[skin]]=True
outer[F[globe|socket]]=False
for _,r,_ in rings:
    outer[r[:2][r[:2]>=0]]=False
    med=r[:,14:27]
    outer[med[med>=0]]=False
ids=np.arange(n)
x,y,z=seq[-1].T
pool=np.flatnonzero(outer&(abs(x)>30)&(abs(x)<65)&(y>-29)&(y<30)&(z>-5))
edges=np.unique(np.sort(np.column_stack((Q.ravel(),np.roll(Q,1,axis=1).ravel())),axis=1),axis=0)
poles=[]
for side,r,_ in rings:
    group=np.unique(F[globe])
    group=group[side*seq[0,group,0]>0]
    poles.append(seq[0,group[np.argmax(seq[0,group,2])]])
print('poles',poles)
def deform(a,blink,prior=None):
    x,y,z=a.T
    active=pool
    index=np.searchsorted(active,ids)
    moving=np.isin(ids,active)
    if blink<=.43:return a.copy()
    desired=np.zeros(n)
    strength=ease((blink-.43)/.57)
    for (side,ring,_),pole in zip(rings,poles):
        edge=seq[-1,ring[2,15:0:-1]]
        X=np.clip(side*x,side*edge[0,0],side*edge[-1,0])
        Y=PchipInterpolator(side*edge[:,0],edge[:,1])(X)
        t=y-Y
        dx=x-pole[0]
        band=ease((side*x-30)/7)*ease((62-side*x)/10)
        desired+=strength*band*(1.16*np.exp(-(t/6.5)**2)-1.34*np.exp(-((t+10)/5)**2)+.69*np.exp(-((t-12)/5)**2))
        for sign in (1,-1):
            group=ring[3:6,sign*np.arange(5,14)]
            desired[group]+=strength*band[group]*np.array([-.22,.14,-.07] if sign>0 else [-.24,.29,-.08])[:,None]
    # Smooth the geometric profile along each material strip, using
    # the row's own Y spacing and leaving the paired contact points intact.
    for side,r,_ in rings:
        for sign in (-1,1):
            patch=r[2:8,sign*np.arange(6,12)]
            assert patch.min()>=0
            yy=y[patch]
            zz=z[patch]+desired[patch]
            blend=np.array([.45,.85,1,1,.85,.4])*strength*ease((side*x[patch[0]]-31)/7)*ease((61-side*x[patch[0]])/10)
            for _ in range(5):
                h=np.maximum(sign*np.diff(yy,axis=0),.08)
                target=(h[1:]*zz[:-2]+h[:-1]*zz[2:])/(h[1:]+h[:-1])
                zz[1:-1]+=.7*blend*(target-zz[1:-1])
            desired[patch]=zz-z[patch]
    def mat(ix,coef):
        mask=moving[ix]
        return coo_matrix((coef[mask],(np.nonzero(mask)[0],index[ix][mask])),shape=(len(ix),len(active))).tocsr()
    f=F[moving[F].any(1)]
    p=a[f]
    norm=np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0])
    e=np.roll(p,1,axis=1)-np.roll(p,-1,axis=1)
    grad=(e[:,:,1]*norm[:,None,0]-e[:,:,0]*norm[:,None,1])
    face=mat(f,-grad)
    ed=edges[moving[edges].any(1)]
    gap=a[ed[:,0]]-a[ed[:,1]]
    length=np.linalg.norm(gap,axis=1)
    reach=np.sqrt((1.37**2-1)*length**2+gap[:,2]**2)
    diff=mat(ed,np.tile([1.,-1.],(len(ed),1)))
    A=vstack([face,diff,-diff],format='csr')
    b=np.r_[.46*(norm*norm).sum(1),reach-gap[:,2],reach+gap[:,2]]
    scale=np.sqrt(A.multiply(A).sum(1).A1)
    keep=scale>1e-9
    A=A[keep].multiply((1/scale[keep])[:,None]).tocsr()
    b=b[keep]/scale[keep]
    # Minimize target error plus local displacement variation, under both
    # half-space families simultaneously. Solve the nonnegative dual.
    from scipy.sparse import eye
    from scipy.sparse.linalg import factorized
    H=eye(len(active))+0.055*(diff.T@diff)
    solve=factorized(H.tocsc())
    At=A.T.tocsr()
    d=desired[active]
    if prior is not None:
        d=prior[active]
        solve=lambda rhs:rhs
    # Integral of linear displacement over oriented XY triangles, per orbit.
    area=np.bincount(f.ravel(),np.repeat(norm[:,2]/6,3),minlength=n)[active]
    V=[area*(side*x[active]>0) for side in (1,-1)]
    for _,r,_ in rings:
        for j in range(1,14):
            pair=r[2,[j,-j]]
            if moving[pair].any():
                V.append((active==pair[0])*1.-(active==pair[1]))
    V=np.array(V)
    inv=solve
    W=np.column_stack([inv(row) for row in V])
    P=W@np.linalg.inv(V@W)
    def solve(rhs):
        candidate=inv(rhs)
        return candidate-P@(V@candidate)
    def obj(lam):
        rhs=d-At@lam
        h=solve(rhs)
        return .5*(rhs@h)+b@lam,b-A@h
    fit=minimize(obj,np.zeros(len(b)),jac=True,method='L-BFGS-B',
                 bounds=[(0,None)]*len(b),options={'gtol':1e-8,'ftol':1e-16,'maxiter':1100})
    h=solve(d-At@fit.x)
    # Feasible origin, so retract numerical overshoot without changing direction.
    shrink=max(1.,np.max((A@h)/b))
    assert shrink<1.02
    h/=shrink
    assert np.max(np.abs(V@h))<1e-6
    assert np.max(A@h-b)<1e-8
    t=a.copy()
    t[active,2]+=h
    return t
from scipy.ndimage import gaussian_filter1d
raw=np.array([deform(a,i/100) for i,a in enumerate(seq)])
corr=gaussian_filter1d((raw-seq)[:,:,2],2.2,axis=0,mode='nearest')
corr*=ease(np.arange(101)/8.)[:,None]
result=np.array([deform(a,i/100,corr[i]) for i,a in enumerate(seq)])
assert np.array_equal(result[:,~outer],seq[:,~outer])

np.savez(trial/'study.npz',before=seq,after=result,f=F,q=Q,mm=mm)
np.testing.assert_array_equal(seq[:,~outer],result[:,~outer])
np.testing.assert_array_equal(seq[0],result[0])
for _,r,_ in rings:
    for j in range(1,16):
        i,k=r[2,[j,-j]]
        np.testing.assert_allclose(result[:,i]-result[:,k],seq[:,i]-seq[:,k],atol=1e-7)

for a in (seq[-1],result[-1]):
    for x in [44.01,38.01,50.01,-45.01]:
        line=cross(a,F[skin],x)
        print(x, np.round([(front(line,y)-.5*(front(line,y-10)+front(line,y+10)))*mm for y in [-11,-10,-8,1]],3))
    print(a[rings[0][1][:6,9],2])
