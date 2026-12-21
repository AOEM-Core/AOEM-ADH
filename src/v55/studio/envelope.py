from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
study=np.load(trial.parent/'v51/evaluated.npz')
rows=list(csv.DictReader((trial.parent/'v50/camera.csv').open()))
r=next(t for t in rows if t['view']=='01_02' and float(t['mm'])==2000)
c=np.array([float(r[k]) for k in ('cx','cy','scale','yaw','pitch','roll')])
v=study['native'][0,100].astype(float)
def view(v):
    p=camera(v,c,mm/2000)
    p[:,:2]=(p[:,:2]-[155,162])*7+[218,139]
    return p
def ease(x):
    x=np.clip(x,0,1)
    return x*x*(3-2*x)
from scipy.sparse import coo_matrix, vstack
from scipy.optimize import minimize
# Shared anterior margin degrees of freedom keep paired vertices together.
rings=list(strips(root))
outer=np.zeros(n,bool)
outer[F[skin]]=True
outer[F[globe|socket]]=False
ids=np.arange(n)
for _,r,_ in rings:
    outer[r[:2]]=False
    medial=r[:5,15:26]
    outer[medial[medial>=0]]=False
    for j in range(1,20):
        ids[r[2,-j]]=r[2,j]
edges=np.unique(np.sort(np.column_stack((Q.ravel(),np.roll(Q,1,axis=1).ravel())),axis=1),axis=0)
# Use actual valid topology. Missing continuations at poles must never index -1.
triplets=[]
for _,r,_ in rings:
    for s in (-1,1):
        region=r[2:,s*np.arange(3,16)]
        for grid in (region,region.T):
            block=np.stack([grid[:-2],grid[1:-1],grid[2:]],axis=-1).reshape(-1,3)
            triplets.extend(block[(block>=0).all(1)])
triplets=np.unique(triplets,axis=0)
def deform(a,blink,prior=None):
    x,y,z=a.T
    u=np.abs(x)-(x<0)
    weight=ease((u-30)/9)*ease((65-u)/15)*ease((y+37)/19)*ease((27-y)/14)*ease((z+5)/9)
    weight*=outer
    # Fixed active set per frame, including both sides of the contact.
    active=pool
    index=np.searchsorted(active,ids)
    moving=np.isin(ids,active)
    desired=(14.8-.036*(y+7)**2-.021*(u-43)**2-z)*weight*ease(blink)
    desired=np.maximum(desired,-2.1*ease((abs(y+7)-4)/6)*ease((9-y)/8)*weight)
    if blink==0:return a.copy()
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
    reach=np.sqrt((2.85**2-1)*length**2+gap[:,2]**2)
    diff=mat(ed,np.tile([1.,-1.],(len(ed),1)))
    A=vstack([face,diff,-diff],format='csr')
    b=np.r_[.55*(norm*norm).sum(1),reach-gap[:,2],reach+gap[:,2]]
    scale=np.sqrt(A.multiply(A).sum(1).A1)
    keep=scale>1e-9
    A=A[keep].multiply((1/scale[keep])[:,None]).tocsr()
    b=b[keep]/scale[keep]
    # Minimize target error plus local displacement variation, under both
    # half-space families simultaneously. Solve the nonnegative dual.
    from scipy.sparse import eye
    from scipy.sparse.linalg import factorized
    H=eye(len(active))+0.2*(diff.T@diff)
    # Reduce the depth step along short outer surface edges.
    w=np.min(weight[ed],axis=1)*np.exp(-((a[ed,1].mean(1)+8)/7)**2)*.55*ease(blink)
    reg=diff.T@diff.multiply(w[:,None])
    # Penalize variation of the depth slope along a chain. Subtract the
    # local reference cap before fitting to avoid flattening its curvature.
    ij=triplets
    lengths=np.linalg.norm(np.diff(a[ij,:2],axis=1),axis=2)
    l,rgt=np.maximum(lengths,.3).T
    frac=l/(l+rgt)
    coeff=np.column_stack([1-frac,-np.ones_like(l),frac])
    bend=mat(ij,coeff)
    strength=1.25*weight[ij[:,1]]*ease(blink)
    cap=-.024*(y+5)**2-.020*(u-43)**2
    residual=((z-cap)[ij]*coeff).sum(1)
    H=H+reg+bend.T@bend.multiply(strength[:,None])
    solve=factorized(H.tocsc())
    At=A.T.tocsr()
    d=desired[active]-diff.T@(gap[:,2]*w)-bend.T@(strength*residual)
    if prior is not None:
        d=prior[active]
        solve=lambda rhs:rhs
    def obj(lam):
        rhs=d-At@lam
        h=solve(rhs)
        return .5*(rhs@h)+b@lam,b-A@h
    fit=minimize(obj,np.zeros(len(b)),jac=True,method='L-BFGS-B',
                 bounds=[(0,None)]*len(b),options={'gtol':1e-8,'ftol':1e-16,'maxiter':1100})
    h=solve(d-At@fit.x)
    # Feasible origin, so retract numerical overshoot without changing direction.
    shrink=max(1.,np.max((A@h)/b))
    if shrink>1.00001:
        # Project back onto violated half-spaces.
        for iteration in range(50):
            violations=A@h-b
            if violations.max()<1e-9:break
            for i in np.flatnonzero(violations>1e-9):
                g=A.getrow(i).toarray().ravel()
                h-=max(0.,g@h-b[i])*g
        shrink=max(1.,np.max((A@h)/b))
    assert shrink<1.01
    h/=shrink
    assert np.max(A@h-b)<1e-8
    t=a.copy()
    t[moving,2]+=h[index[moving]]
    assert np.array_equal(a[~outer],t[~outer])
    return t
seq=study['native'][0].astype(float)
from scipy.ndimage import gaussian_filter1d
x,y,z=seq[0].T
pool=np.unique(ids[outer&(abs(x)>26)&(abs(x)<69)&(y>-43)&(y<35)&(z>-15)])
raw=np.array([deform(a,i/100) for i,a in enumerate(seq)])
corr=gaussian_filter1d((raw-seq)[:,:,2],2.2,axis=0,mode='nearest')
corr*=ease(np.arange(101)/8.)[:,None]
result=np.array([deform(a,i/100,corr[i]) for i,a in enumerate(seq)])
np.savez(trial/'study.npz',before=seq,after=result,f=F,q=Q,mm=mm)
t=result[-1]
def front(p,y):
    a,b=p.transpose(1,0,2)
    keep=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[keep],b[keep]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))
image=Image.new('RGB',(1180,889),bg)
d=ImageDraw.Draw(image)
label(d,25,15,'闭眼侧面   /   固定眼球与内壁，只试外形',28)
label(d,786,23,'V14.55    ·    闭眼试验，未验收',20,muted)
with (trial/'chord.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','x','offset_mm','contact_span_mm'])
    for col,a in enumerate((v,t)):
        left=25+575*col
        label(d,left,69,['51　原始内折','55　外凸试形'][col],23,blue)
        p=view(a)
        p[:,:2]=(p[:,:2]-[218,139])*1.3+[276,155]
        image.paste(render(p,0,555,328,9.1*c[2],False)[0],(left,111))
        for side,r,_ in strips(root):
            for j in range(5,14):
                x=a[r[2,j],0]+.0001
                seg=cross(a,F[skin],x)
                delta=(front(seg,-8)-(front(seg,-18)+front(seg,2))/2)*mm
                writer.writerow([51+4*col,x,delta,np.linalg.norm(a[r[1,j]]-a[r[2,j]])*mm])
        d.rectangle((left,456,left+555,795),panel)
        def xy(b):
            return (left+300-b[2]*11,595-b[1]*11)
        for mask0,color in [(globe,'#65baff'),(socket,'#b3bdca'),(skin,'#28ce7e' if col else '#fa616b')]:
            seg=cross(a,F[mask0],44.01)
            for b,e in seg:
                if max(abs(b[1]),abs(e[1]))<18 and min(b[2],e[2])>-21 and max(b[1],e[1])<12:
                    d.line([xy(b),xy(e)],color,3)
        top,mid,low=[front(seg,y) for y in (2,-8,-18)]
        d.line([xy([0,2,top]),xy([0,-18,low])],'#ffe198',2)
        delta=(mid-(top+low)/2)*mm
        label(d,left+282,475,'中央附近纵切',19)
        label(d,left+282,510,'相对黄线  %+.2f mm'%delta,19)
        print('offset',delta)
label(d,25,809,'朝左为前方。红、绿均来自三角面切线，蓝色为眼球，灰色为内壁。',18)
label(d,25,845,'黄线连接同一切面上下两点。中点向前为正，单位为 GNM 模型毫米。',18,muted)
image.save(trial/'profile.png')
image=Image.new('RGB',(1470,1100),bg)
d=ImageDraw.Draw(image)
label(d,20,12,'眉弓到面颊　/　固定眼球，检查睑面连续性',26)
for j,i in enumerate([0,50,100]):
    for k,(a,key) in enumerate([(seq[i],'02_04'),(result[i],'02_04'),(result[i],'02_01'),(result[i],'02_02')]):
        row=next(rr for rr in rows if rr['view']==key and float(rr['mm'])==2000)
        cc=np.array([float(row[z]) for z in ('cx','cy','scale','yaw','pitch','roll')])
        p=camera(a,cc,mm/2000)
        mag=[3.7,3.7,3.6,2.5][k]
        p[:,:2]=(p[:,:2]-[[163,229],[163,229],[228,238],[265,240]][k])*mag+[241,125]
        im,_=render(p,0,476,246,mag*cc[2],False)
        pen=ImageDraw.Draw(im)
        pen.rectangle((0,0,132,27),panel)
        label(pen,5,0,['51　侧面','55　侧面','55　斜面','55　正面'][k]+f' {i}%',15)
        image.paste(im,(14+486*j,60+257*k))
image.save(trial/'wide.png')
