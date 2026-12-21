"""Static surface study. Inputs and calibrated camera tables are local."""
from pathlib import Path
import sys,numpy as np,csv,json
from PIL import Image,ImageDraw,ImageFont
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera,load,inputs,visible,matrix
app,sel,model,old,font,_,_,refs,dest=map(Path,sys.argv[1:10])
base=model.parent.parent
v46,face,eye,g,group,ids=load(app,base,sel)
mm=json.loads((old/'scale.json').read_text())['model_mm_per_u']
study=np.load(dest.parent/'v63/profile.npz')
v=study['fit']
q=study['q']
f=study['f']

skin=(np.fromfile(app/'regions.bin','u1',offset=32)[f]&1).all(1)
socket=g['eye_sockets'][f].any(1)&~g['eyes'][f].any(1)&~skin
ch=json.loads((app/'socket.json').read_text())['chart']
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v48/studio'))
from support import strips
rings=list(strips(app))

def cut(mesh,x,face=face):
    U=mesh[face]
    V=np.roll(U,1,axis=1)
    mask=(U[:,:,0]>x)!=(V[:,:,0]>x)
    u,b=U[mask],V[mask]
    return (u+(b-u)*((x-u[:,0])/(b[:,0]-u[:,0]))[:,None]).reshape(-1,2,3)
def depth(seg,y):
    l,h=seg.transpose(1,0,2)
    ok=(l[:,1]>y)!=(h[:,1]>y)
    l,h=l[ok],h[ok]
    if not ok.any():return np.nan
    return np.max(l[:,2]+(h[:,2]-l[:,2])*(y-l[:,1])/(h[:,1]-l[:,1]))

def overlap(v,faces,globe):
    """Intersection vertices of projected triangle pairs, with linear weights."""
    e=v[globe]
    norm=np.cross(e[:,1]-e[:,0],e[:,2]-e[:,0])
    outward=np.sign(np.median(norm[e[:,:,2].mean(1)>16,2]))
    e=e[norm[:,2]*outward>0]
    lo=e[:,:,:2].min(1);hi=e[:,:,:2].max(1)
    A=[];B=[]
    for i,t in enumerate(v[faces]):
        x,y=t[:,:2].min(0);X,Y=t[:,:2].max(0)
        idx=np.flatnonzero((lo[:,0]<=X)&(lo[:,1]<=Y)&(hi[:,0]>=x)&(hi[:,1]>=y))
        A.extend([i]*len(idx));B.extend(idx)
    ix=faces[A];t=v[ix];e=e[B]
    def det(a,b):return a[...,0]*b[...,1]-a[...,1]*b[...,0]
    def bary(t,p):
        a=t[:,0,None];u=t[:,1,None]-a;w=t[:,2,None]-a
        d=det(u,w)
        d[abs(d)<1e-10]=np.nan
        m=det(p-a,w)/d;n=det(u,p-a)/d
        return np.stack([1-m-n,m,n],-1)
    a=np.repeat(t,3,axis=1);b=np.tile(e,(1,3,1))
    u=np.repeat(np.roll(t,1,1),3,axis=1)-a
    w=np.tile(np.roll(e,1,1),(1,3,1))-b
    den=det(u,w);den[abs(den)<1e-10]=np.nan
    p=np.concatenate([t,e,a+u*(det(b-a,w)/den)[:,:,None]],1)
    m=bary(t,p);n=bary(e,p)
    rows,k=np.where((m.min(2)>=-1e-8)&(n.min(2)>=-1e-8))
    z=(e[rows,:,2]*n[rows,k]).sum(1)
    return ix[rows],m[rows,k],z
def ease(t):
    u=np.clip(t,0,1)
    return u*u*(3-2*u)
n=len(v)
x,y,z=v.T
ids=np.arange(n)
liner=socket.copy()
for _,r,_ in rings:liner|=np.isin(f,r[:2].ravel()).all(1)
wall=f[liner&(v[f,2].min(1)>0)]
ix,coeff,ez=overlap(v,wall,eye)
gap=(z[ix]*coeff).sum(1)-ez
print('front wall',len(wall),'samples',len(gap),np.percentile(gap,[0,5,50,95]),(gap<0).sum())

from scipy.sparse import coo_matrix,vstack
from scipy.optimize import minimize
edges=np.unique(np.sort(np.column_stack((q.ravel(),np.roll(q,1,axis=1).ravel())),axis=1),axis=0)
def deform(a,F):
    outer=np.zeros(n,bool)
    outer[F[skin]]=True
    inner=np.zeros(n,bool)
    inner[F[liner]]=True
    outer[inner]=False
    desired=np.zeros(n)
    window=np.zeros(n)
    for side,r,_ in rings:
        globe=a[np.unique(eye)]
        p=globe[(side*globe[:,0]>0)&(globe[:,2]<0)]
        sol=np.linalg.lstsq(np.c_[p*2,np.ones(len(p))],(p*p).sum(1),rcond=None)[0]
        C=sol[:3];R=np.sqrt(sol[3]+C@C)
        pole=globe[side*globe[:,0]>0,2].max()
        dx=x-C[0];dy=y-C[1]
        w=ease((21-abs(dx))/13)*ease((21-dy)/13)*ease((dy+22)/11)*ease((z-6)/9)
        w*=ease((22-abs(dx))/10)
        window+=w
        # A single common cap across both lids, blended into the surrounding skin.
        cap=C[2]+np.sqrt(np.maximum(0,(pole-C[2]+2.45)**2-dx*dx-dy*dy))
        desired+=w*np.clip(cap-z,-5,2.2)
    moving=(outer|inner)&(window>.0001)&~g['eyes']
    moving&=(abs(abs(x)-44)<22)&((abs(y+8)>5)|(abs(abs(x)-44)<11))
    for _,r,_ in rings:
        moving[r[:5,13:28]]=False
        moving[r[:5,[0,1,2,-1,-2]]]=False
    active=np.flatnonzero(moving)
    index=np.searchsorted(active,ids)
    desired[inner]=0
    for _,r,_ in rings:
        for j in range(1,16):
            desired[r[1,[j,-j]]]=desired[r[2,j]]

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
    M=mat(ix,coeff)
    A=vstack([face,diff,-diff,-M],format='csr')
    b=np.r_[.46*(norm*norm).sum(1),reach-gap[:,2],reach+gap[:,2],np.maximum(.02,wallgap-.22)]
    scale=np.sqrt(A.multiply(A).sum(1).A1)
    keep=scale>1e-9
    A=A[keep].multiply((1/scale[keep])[:,None]).tocsr()
    b=b[keep]/scale[keep]
    # Minimize target error plus local displacement variation, under both
    # half-space families simultaneously. Solve the nonnegative dual.
    from scipy.sparse import eye as identity
    from scipy.sparse.linalg import factorized
    H=identity(len(active))+0.12*(diff.T@diff)+.24*((diff.T@diff)@(diff.T@diff))
    sample_weight=window[ix].min(1)*ease((y[ix].mean(1)+9)/5)
    weights=sample_weight**2*.07
    H+=M.T@M.multiply(weights[:,None])
    solve=factorized(H.tocsc())
    At=A.T.tocsr()
    d=desired[active]
    d+=M.T@(weights*(.32-wallgap))
    V=[]
    for _,r,_ in rings:
        for row in (1,2):
            for j in range(1,16):
                pair=r[row,[j,-j]]
                if moving[pair].any():V.append((active==pair[0])*1.-(active==pair[1]))
            if row==2:
                for j in range(1,16):
                    pair=r[[1,2],j]
                    if moving[pair].all() and moving[r[[1,2],-j]].all():V.append((active==pair[0])*1.-(active==pair[1]))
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

wallgap=gap
candidate=deform(v,f)
assert np.array_equal(candidate[g['eyes']],v[g['eyes']])
np.savez(dest/'profile.npz',original=v,fit=candidate,f=f,q=q,mm=mm,camera=study['camera'])
newgap=(candidate[ix,2]*coeff).sum(1)-ez
print('gap',np.percentile(newgap,[0,5,50,95]))
for a in (v,candidate):
    print('depth',np.round([depth(cut(a,-44),h) for h in range(18,-21,-2)],1))
