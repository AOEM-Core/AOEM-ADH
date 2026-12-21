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
study=np.load(dest.parent/'v66/profile.npz')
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

out=v.copy()

# Paired rear margin slides in depth independently from anterior lip.
from scipy.optimize import minimize,LinearConstraint
def fitwall(a):
    vars=[]
    for _,r,_ in rings:
        for j in range(5,14):
            vars.extend([[r[1,j],r[1,-j]],[r[0,-j]],[r[0,j]]])
    fixed=set(i for col in vars for i in col)
    for i in np.unique(wall):
        if i not in fixed and abs(abs(a[i,0])-44)<12 and -17<a[i,1]<13 and a[i,2]>10 and not np.any(f[skin]==i):
            vars.append([i])
    basis=np.zeros((len(a),len(vars)))
    for col,group in enumerate(vars):basis[group,col]=1
    M=(basis[ix]*coeff[:,:,None]).sum(1)
    keep=M.sum(1)>1.e-7
    M=M[keep];d=gap[keep]
    # equal weight per variable plus gap fit
    H=M.T@M+np.eye(len(vars))*1.3
    b=M.T@(d-.36)
    H/=100;b/=100
    p=a[f]
    i,j,k=p.transpose(1,0,2)
    norm=np.cross(j-i,k-i)
    e=np.roll(p,1,axis=1)-np.roll(p,-1,axis=1)
    G=(e[:,:,1]*norm[:,None,0]-e[:,:,0]*norm[:,None,1])
    T=(basis[f]*G[:,:,None]).sum(1)
    use=np.any(T!=0,axis=1)
    area=LinearConstraint(T[use],-.45*(norm[use]**2).sum(1),np.inf)
    U=basis[q.ravel()]-basis[np.roll(q,1,1).ravel()]
    dif=a[q.ravel()]-a[np.roll(q,1,1).ravel()]
    bound=np.sqrt((1.8**2-1)*(dif*dif).sum(1)+dif[:,2]**2)
    pick=np.any(U!=0,axis=1)
    limit=LinearConstraint(U[pick],(-bound-dif[:,2])[pick],(bound-dif[:,2])[pick])
    # Start with the tightest gap constraint per dominant vertex, then
    # include all violated rows before accepting a step.
    keep=np.zeros(len(d),bool)
    keep[np.unique(np.argmin(np.where(M>0.4,d[:,None],np.inf),axis=0))]=True
    step=np.zeros(len(vars))
    for iteration in range(20):
        result=minimize(lambda u:(.5*u@H@u+b@u,H@u+b),step,jac=True,
        method='SLSQP',bounds=[(-.44,1.8) if len(col)>1 else (-3.85,2.8) for col in vars],
        constraints=[area,limit,LinearConstraint(M[keep],.185-d[keep],np.inf)],options={'ftol':1.e-8})
        assert result.success,result.message
        step=result.x
        bad=M@step+d<.185-1.e-7
        if not bad.any():break
        keep|=bad
    assert not bad.any()
    a[:,2]+=basis@result.x
    return a
out=fitwall(out)

for mesh in (v,out):
    ix,coeff,ez=overlap(mesh,wall,eye)
    gap2=(mesh[ix,2]*coeff).sum(1)-ez
    mid=(abs(abs((mesh[ix,0]*coeff).sum(1))-44)<6)&(abs((mesh[ix,1]*coeff).sum(1)+2)<10)
    print('central axial clearance',np.percentile(gap2[mid],[0,50,95,100]),'wall min',gap2.min())
    for h in [-44,44]:
        seg=cut(mesh,h,f[skin])
        print(h,np.round([depth(seg,b) for b in range(3,-14,-1)],2))
    for _,r,_ in rings:
        print('band',np.linalg.norm(mesh[r[1,9]]-mesh[r[2,9]]))
assert np.array_equal(v[g['eyes']],out[g['eyes']])
np.savez(dest/'profile.npz',original=v,fit=out,f=f,q=q,mm=mm,camera=study['camera'])
