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

from collections import defaultdict
adj=defaultdict(list)
def edge(a,b):return tuple(sorted((int(a),int(b))))
for i,row in enumerate(q):
    for a,b in zip(row,np.roll(row,-1)):adj[edge(a,b)].append(i)

L={frozenset(row):i for i,row in enumerate(q)}

def grow(r):
    start=set(r[1])
    mask=set(r[0])
    faces=set()
    for k in range(12):
        faces.update(i for i,row in enumerate(q) if start.intersection(row) and not mask.intersection(row))
        start=set(q[list(faces)].ravel())
        bnd=defaultdict(set)
        for i in faces:
            for a,b in zip(q[i],np.roll(q[i],1)):
                if a in set(r[1]) and b in set(r[1]):continue
                if len(set(adj[edge(a,b)])&faces)==1:
                    bnd[a].add(b);bnd[b].add(a)
        yield faces.copy(),bnd

def order(D,start):
    ring=[start]
    while True:
        choices=D[ring[-1]]-set(ring)
        if not choices:break
        ring.append(min(choices,key=lambda j:-v[j,1]))
    assert len(ring)==len(D) and ring[0] in D[ring[-1]]
    return np.array(ring)

from scipy.interpolate import RBFInterpolator
from scipy.ndimage import gaussian_filter1d
P=list(v.copy());added=[];remove=set();paths=[]
def add(p):
    a=np.arange(len(P),len(P)+len(p))
    P.extend(p)
    return a
for s,r,_ in rings:
    S,D=list(grow(r))[8]
    outer=order(D,max(D,key=lambda j:s*v[j,0]))
    for j in (38,49):
        h=next(iter(set(adj[edge(outer[j-1],outer[j])])-S))
        if outer[j+1] in q[h]:
            S.add(h)
            outer[j]=next(iter(set(q[h])-set(outer)))
    assert len(outer)==52
    start=r[0]
    remove.update(S)
    for j in range(40):remove.add(L[frozenset(r[:2,[j,(j+1)%40]].ravel())])
    def put(row):
        added.append(row if s==1 else row[::-1])
    def join(A,B):
        for j in range(len(A)):put([A[j-1],B[j-1],B[j],A[j]])
    # Smooth skin samples approximate depth only. New quad connectivity is explicit.
    src=np.unique(q[list(S)])
    src=src[~np.isin(src,r[:3])]
    samples=v[np.r_[src,outer]]
    kernel=RBFInterpolator(samples[:,:2],samples[:,2],smoothing=3.)
    j=np.arange(40)
    u=np.minimum(j,40-j)/20
    ang=np.pi*u
    x=71.3-42.4*(.55*u+.45*(1-np.cos(ang))*.5)
    x+=.78*(s<0)
    y=-6.43-.38*(s<0)-2.88*np.sin(ang)**1.45
    z=np.interp(x,np.abs(v[r[2,:16],0])[::-1],v[r[2,:16],2][::-1])
    z=gaussian_filter1d(z,.64,mode='wrap')
    sign=np.sign(np.sin(np.pi*j/20));sign[[0,20]]=0
    y+=sign*.00001
    rim=np.c_[s*x,y,z]
    rear=rim.copy();rear[:,2]-=.88
    rear[:,1]+=sign*.035
    rear[20,0]+=s*.03
    rear[0,0]-=s*.14
    rear[16:25,2]+=.05
    if s<0:
        rear[15:20,0]+=[.55,1.35,.96,.56,.31]
        rear[21:26,0]=rear[19:14:-1,0]
        rim[15:20,0]+=[.55,1.35,.96,.56,.31]
        rim[21:26,0]=rim[19:14:-1,0]
    rear[20,2]-=.5
    rear[:,2]+=1.0*np.clip((u-.6)/.32,0,1)
    rim[:,2]+=1.35*np.clip((u-.6)/.32,0,1)
    z=rim[:,2]
    A=add(rear);B=add(rim)
    join(start,A);join(A,B)
    layers=[B]
    # Move excess columns into the orbital periphery.
    skip={3,10,18,30,38,46}
    mapping=[];trans={};k=0
    for l in range(40):
        if k in skip:
            trans[l]=k
            mapping.append(k+1);k+=2
        else:mapping.append(k)
        k+=1
    assert k==52
    target=gaussian_filter1d(v[outer],1.35,axis=0,mode='wrap')[mapping]
    target[20,1]=y[20]
    target[0,1]=y[0]
    for a in [.035,.102,.21,.36,.54,.72,.87]:
        pts=(1-a)*rim+a*target
        pts[:,1]+=sign*(.28*np.exp(-a*6))
        pts[:,2]=kernel(pts[:,:2])
        blend=min(1.,a*4)
        pts[:,2]=(1-blend)*(z+.3*min(1,a*20))+blend*pts[:,2]
        C=add(pts)
        join(B,C);B=C;layers.append(B)
    k=0
    for l in range(40):
        if l in trans:
            put([B[l],outer[k],outer[k+1],outer[k+2]])
            k+=2
        put([B[l],outer[k],outer[(k+1)%52],B[(l+1)%40]])
        k+=1
    # Relax peripheral transitions across the three-to-one steps.
    nbr=defaultdict(set)
    for row in added[-406:]:
        for l,h in zip(row,row[1:]+row[:1]):
            nbr[l].add(h);nbr[h].add(l)
    for it in range(7):
        buf=np.array(P)
        for layer in layers[-4:]:
            for i in layer:
                P[i]=.48*buf[i]+.52*buf[list(nbr[i])].mean(0)
    paths.append(layers)
Q=np.vstack([np.delete(q,sorted(remove),axis=0),added]).astype(int)
points=np.array(P)

# Enforce oriented convex corners using local tangent planes.
from scipy.optimize import minimize
def orient(p):
    return np.cross(np.roll(p,1,axis=1)-p,np.roll(p,-1,axis=1)-p)
N=orient(points[added]).mean(1)
N/=np.linalg.norm(N,axis=1)[:,None]
Qadd=np.array(added)
active=set()
for iteration in range(5):
    p=points[Qadd]
    dot=(orient(p)*N[:,None]).sum(2)
    bad=np.where(dot.min(1)<.035)[0]
    if not len(bad):break
    active.update(Qadd[bad].ravel())
    var=np.array(sorted(active))
    use=np.isin(Qadd,var).any(1)
    tri=Qadd[use]
    orig=points[var].copy()
    def cost(t):
        x=t.reshape(-1,3)
        points[var]=orig+x
        p=points[tri]
        l=np.roll(p,1,1)-p;h=np.roll(p,-1,1)-p
        n=N[use,None]
        err=np.minimum(0,(np.cross(l,h)*n).sum(2)-.10)
        dl=np.cross(h,n)*err[:,:,None]
        dh=np.cross(n,l)*err[:,:,None]
        grad=np.roll(dl,-1,1)+np.roll(dh,1,1)-dl-dh
        g=np.zeros_like(points)
        np.add.at(g,tri,grad)
        return .5*((x*x).sum()+600*(err*err).sum()),(x+600*g[var]).ravel()
    locks=(var>=len(v))&(((var-len(v))%360)<120)
    bounds=[(0,0) if lock else (-1.8,1.8) for lock in np.repeat(locks,3)]
    res=minimize(cost,np.zeros(orig.size),jac=True,bounds=bounds,method='L-BFGS-B')
    cost(res.x)
print('adjusted corners',len(active))
used,inv=np.unique(Q,return_inverse=True)
Q=inv.reshape(Q.shape)
from collections import Counter
def boundary(t):
    cnt=Counter(edge(i,j) for i,j in zip(t.ravel(),np.roll(t,1,1).ravel()))
    return {k:c for k,c in cnt.items() if c!=2}
assert boundary(used[Q])==boundary(q)
assert not set(np.flatnonzero(g['eyes']))-set(used)
np.savez(dest/'patch.npz',fit=points[used],q=Q,base=v,baseq=q,rows=np.searchsorted(used,paths),mm=mm,ids=used,count=len(added))
print('removed/new',len(remove),len(added),len(used),len(Q))
