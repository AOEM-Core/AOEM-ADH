from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
prev=np.load(trial.parent/'v58/study.npz')
seq=prev['after']
rings=list(strips(root))
windows={'04_02':[(194,240,258,272),(295,341,258,272)],'09_06':[(115,212,319,342),(328,425,319,342)]}
from scipy.ndimage import gaussian_filter
def trace(key,side):
    gray=np.asarray(Image.open(next(refs.glob('*/'+key+'_*.png'))).convert('L'),float)
    l,r,y,b=windows[key][int(side>0)]
    crop=gaussian_filter(gray[y:b,l:r+1],(.7,1.1))
    idx=np.argmin(crop,axis=0)
    assert idx.min()>0 and idx.max()<len(crop)-1
    a,m,c=crop[idx[None,:]+np.arange(-1,2)[:,None],np.arange(len(idx))]
    sub=idx+.5*(a-c)/(a+c-2*m)
    return sub[::side]/(r-l)
def model(a,side,r):
    p=a[r[2,15:0:-1]]
    return side*p[:,0],-p[:,1]
u=np.linspace(0,1,101)
def chord(t):
    return t-np.linspace(t[0],t[-1],len(t))
def refcurve(key,side):
    t=trace(key,side)
    return chord(np.interp(u,np.linspace(0,1,len(t)),t))
def arc(a,side,r):
    x,y=model(a,side,r)
    assert np.all(np.diff(x)>0)
    return chord(np.interp(u,(x-x[0])/(x[-1]-x[0]),y))/(x[-1]-x[0])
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
    outer[r[:4][r[:4]>=0]]=False
    med=r[:,14:27]
    outer[med[med>=0]]=False
ids=np.arange(n)
x,y,z=seq[-1].T
pool=np.flatnonzero(outer&(abs(x)>30)&(abs(x)<65)&(y>-20)&(y<30)&(z>-5))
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
poles=[]
for side,r,_ in rings:
    group=np.unique(F[globe])
    group=group[side*seq[0,group,0]>0]
    poles.append(seq[0,group[np.argmax(seq[0,group,2])]])
print('poles',poles)
def deform(a,blink,prior=None):
    x,y,z=a.T
    u=np.abs(x)-(x<0)
    weight=ease((u-30)/9)*ease((65-u)/15)*ease((y+37)/19)*ease((27-y)/14)*ease((z+5)/9)
    weight*=outer
    # Fixed active set per frame, including both sides of the contact.
    active=pool
    index=np.searchsorted(active,ids)
    moving=np.isin(ids,active)
    if blink<=.30:return a.copy()
    desired=np.zeros(n)
    strength=ease((blink-.30)/.7)
    for (side,ring,_),pole in zip(rings,poles):
        edge=a[ring[2,15:0:-1]]
        X=np.clip(side*x,side*edge[0,0],side*edge[-1,0])
        Y=PchipInterpolator(side*edge[:,0],edge[:,1])(X)
        t=y-Y
        dx=x-pole[0]
        dy=y-pole[1]
        ramp=ease(t/7)*ease((21-y)/10)
        dome=np.exp(-((dx/12.5)**2+(dy/10.5)**2))
        desired+=strength*3.1*dome*ramp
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
    reach=np.sqrt((1.65**2-1)*length**2+gap[:,2]**2)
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
    H=eye(len(active))+0.34*(diff.T@diff)
    solve=factorized(H.tocsc())
    At=A.T.tocsr()
    d=desired[active]
    if prior is not None:
        d=prior[active]
        solve=lambda rhs:rhs
    # Integral of linear displacement over oriented XY triangles, per orbit.
    area=np.bincount(f.ravel(),np.repeat(norm[:,2]/6,3),minlength=n)[active]
    V=np.array([area*(side*x[active]>0) for side in (1,-1)])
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

x0,y0,z0=seq[0].T
mask=np.zeros(n,bool)
mask[F[skin]]=True
mask[F[socket|globe]]=False
dx=np.abs(x0)-44
rho=np.sqrt((dx/24)**2+(y0/19)**2)
lift=ease((2.10-rho)/.90)*ease((z0+74)/30)
lift*=ease((abs(x0)-6)/16)*ease((y0+33)/10)
lift[g["eyes"]]=1
lift[F[socket|globe]]=1
for _,r,_ in rings:
    lift[r[:4][r[:4]>=0]]=1
bridge=mask*(1-lift)*ease((z0-9)/9)*np.exp(-.5*(x0/12)**2-.5*((y0+1)/15)**2)*ease((y0+29)/11)*ease((39-y0)/12)*ease((26-abs(x0))/7)

offset=(2*lift-1.2*bridge)/mm
assert offset[seq[0,:,2].argmax()]==0
result[:,:,2]+=offset
np.savez(trial/'study.npz',before=seq,after=result,f=F,q=Q,mm=mm,offset=offset,lift=lift,bridge=bridge)
t=result[-1]
assert np.allclose(result[:,F[globe],2]-seq[:,F[globe],2],2/mm)
mid=np.load(trial.parent/'v55/study.npz')['after']
np.testing.assert_array_equal(result[:,:,:2],seq[:,:,:2])
with (trial/'metrics.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','side','peak_percent','fit_mae_percent','check_mae_percent','slope_percent'])
    for version,a in [(58,seq[-1]),(59,result[-1])]:
        for s,r,_ in rings:
            x,y=model(a,s,r)
            t=arc(a,s,r)
            writer.writerow([version,s,100*t.max(),*[100*abs(t-refcurve(key,s)).mean() for key in windows],100*(y[-1]-y[0])/(x[-1]-x[0])])
for side,r,_ in rings:
    j=np.r_[1:16,-15:0]
    for row in (1,2):
        np.testing.assert_allclose((seq-result)[-1,r[row,1:16]],(seq-result)[-1,r[row,-np.arange(1,16)]],atol=1e-7)
    print('span max',np.max(np.linalg.norm(result[:,r[1,j]]-result[:,r[2,j]],axis=2))*mm)
np.savez(trial/'indices.npz',eye=F[globe],back=np.concatenate([r[1,1:16] for _,r,_ in rings]),liner=np.unique(F[socket]))
rows=list(csv.DictReader((trial.parent/'v50/camera.csv').open()))
image=Image.new('RGB',(1470,1100),bg)
d=ImageDraw.Draw(image)
label(d,20,12,'眉弓到面颊　/　眼球和睑缘一同前移，鼻根后收',26)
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
        label(pen,5,0,['58　侧面','59　侧面','59　斜面','59　正面'][k]+f' {i}%',15)
        image.paste(im,(14+486*j,60+259*k))
image.save(trial/'wide.png')

image=Image.new('RGB',(1260,734),bg)
d=ImageDraw.Draw(image)
label(d,24,12,'芽　/　闭眼弧线与正面白模',28)
styles=[('04_02','#f6bf72'),('09_06','#dda2ef'),('58','#ff8888'),('59','#79caff')]
for i,(name,color) in enumerate(styles):
    label(d,530+i*175,18,('V09B ' if i<2 else 'V14.')+name,18,color)
for j,(s,r,_) in enumerate(rings[::-1]):
    x0=25+j*620
    label(d,x0,78,'画面'+('左' if s<0 else '右')+'眼　　内眦 → 外眦',19)
    for y in (0,5,10):
        yy=125+y*11
        d.line((x0+50,yy,x0+590,yy),'#374965',1)
        label(d,x0,yy-12,str(y)+'%',15,muted)
    for name,color in styles:
        vals=refcurve(name,s) if name in windows else arc((seq if name=='58' else result)[-1],s,r)
        d.line(list(zip(x0+50+u*520,125+vals*1100)),color,3)
    a=[seq,result][j][-1]
    p=a*[3.8,-3.8,1]+[300,142,0]
    im,_=render(p,0,600,320,3.8,False)
    image.paste(im,(x0,326))
    label(d,x0,289,['V14.58','V14.59'][j]+'　正交正面',19,blue)
label(d,22,665,'图中弧高以眼宽为单位，纵向放大约两倍。两端对齐后比较形状，未比较眼角绝对位置。',18,muted)
label(d,22,698,'参考取睫毛根部暗线，模型取睑缘前排。两者存在偏差，曲线仅作辅助。',18,muted)
image.save(trial/'front.png')

def front(seg,y):
    a,b=seg.transpose(1,0,2)
    take=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[take],b[take]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))
canvas=Image.new('RGB',(1480,904),bg)
d=ImageDraw.Draw(canvas)
label(d,24,16,'睑缘与眼表　/　全闭同机位复核',29)
label(d,805,25,'蓝色眼表　·　灰色内层　·　浅色皮肤与睑缘',19,muted)
cc=next(r for r in rows if r['view']=='02_04' and float(r['mm'])==2000)
cc=np.array([float(cc[k]) for k in ('cx','cy','scale','yaw','pitch','roll')])
with (trial/'cuts.csv').open('w',newline='') as fh:
    writer=csv.writer(fh)
    writer.writerow(['version','x','y','chord_mm'])
    for col,(version,a) in enumerate([(58,seq[-1]),(55,mid[-1]),(59,result[-1])]):
        left=17+485*col
        label(d,left,76,['58　过渡调整','55　原始闭合','59　上睑弧面'][col],22,blue)
        p=camera(a,cc,mm/2000)
        p[:,:2]=(p[:,:2]-[163,229])*4.3+[235,140]
        canvas.paste(render(p,0,470,285,4.3*cc[2],False)[0],(left,119))
        im=Image.new('RGB',(470,374),panel)
        e=ImageDraw.Draw(im)
        def xy(b):return 250-b[2]*10,143-b[1]*10
        for group,color in [(globe,'#63afff'),(socket,'#99adc4'),(skin,'#f9e1b4')]:
            seg=cross(a,F[group],44.01)
            for b,h in seg:e.line([xy(b),xy(h)],color,3)
        canvas.paste(im,(left,416))
        for x in [44.01,38.01,50.01,-45.01,-39.01,-51.01]:
            line=cross(a,F[skin],x)
            for y in [-8,-10,-11]:
                delta=(front(line,y)-.5*(front(line,y-10)+front(line,y+10)))*mm
                writer.writerow([version,x,y,delta])
                if x==44.01:print(version,y,round(delta,3))
label(d,22,808,'下排为同一纵切面。鼻尖朝左，切面穿过眼球中央附近。',20)
label(d,22,851,'睑缘后排间距取网格点到最近眼球三角面的距离，不能据此认定组织厚度。',18,muted)
canvas.save(trial/'comparison.png')
