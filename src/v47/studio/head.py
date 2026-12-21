"""Sagittal views registered by nose tip and crown height. Unscaled values kept separately."""
from sections import *
from PIL import ImageDraw
base=root.parent
def cross(v,f,x):
    t=v[f]
    ok=t[:,:,0]>x
    t=t[ok.any(1)&~ok.all(1)]
    a=t;b=np.roll(t,1,axis=1)
    valid=(a[:,:,0]>x)!=(b[:,:,0]>x)
    a=a[valid];b=b[valid]
    return (a+(b-a)*((x-a[:,0])/(b[:,0]-a[:,0]))[:,None]).reshape(-1,2,3)
def sphere(v):
    t=np.linalg.lstsq(np.c_[2*v,np.ones(len(v))],(v*v).sum(1),rcond=None)[0]
    return t[:3],np.sqrt(t[3]+t[:3]@t[:3])
def extremity(a,s):
    return a[s*a[:,0]>=np.max(s*a[:,0])-.25].mean(0)
def extract(name,side,frame):
    if name in ('D87','V13'):
        data=np.load(base/(name+'.npz'))
        def ob(i):
            return data[f'v{i}'][:,[0,2,1]]*[1000,1000,-1000],data[f'f{i}']
        if name=='D87':
            head=ob(22);eye=ob(3 if side>0 else 1)
            lids=[ob(i) for i in ([14,15,17,18] if side>0 else [12,13,19,20])]
            center=radius=None
            banks=[k[0] for k in lids[:2]]
        else:
            head=ob(3);eye=ob(2 if side>0 else 1);lids=[]
            center,radius=sphere(eye[0][eye[0][:,2]<eye[0][:,2].mean()+1])
            gr=np.load(base/'g.npz')
            banks=[head[0][gr['EyelidInner'+q]] for q in ('Top','Bottom')]
            banks=[b[side*b[:,0]>0] for b in banks]
        corners=[np.mean([extremity(b,s) for b in banks],0) for s in [-side,side]]
    else:
        v=frame;head=(v,F[skin]);eye=(v,F[globe]);lids=[(v,F[socket])]
        ev=v[np.unique(eye[1])];ev=ev[side*ev[:,0]>0]
        ids=np.frombuffer(raw,'<i4',n,16+16*m+4*np.frombuffer(raw,'<i4',4)[3])
        posterior=v[(ids>0)&(side*v[:,0]>0)]
        center,radius=sphere(posterior[posterior[:,2]<=posterior[:,2].mean()+3])
        r=chart[int(side<0)][4][1]
        corners=v[[r[20],r[0]]]
    a=head[0][np.unique(head[1])]
    nose=a[a[:,2].argmax()]
    scale=100/(a[:,1].max()-nose[1])
    e=eye[0][np.unique(eye[1])];e=e[side*e[:,0]>0]
    apex=e[e[:,2].argmax()]
    x=center[0] if center is not None else apex[0]
    planes=[cross(*head,x),cross(*head,.001),cross(*eye,x)]+[cross(*o,x) for o in lids]
    def front(p,lo,hi):
        a=p.reshape(-1,3)
        b=a[(a[:,1]>nose[1]+lo/scale)&(a[:,1]<nose[1]+hi/scale)]
        return b[b[:,2].argmax()]
    refs=[front(planes[0],26,38),front(planes[1],12,23),front(planes[0],-6,9),*corners]
    def norm(p):return (p-nose)*scale
    row=[name,side,'mm' if name in ('D87','V13') else 'model',scale,*nose,
        *(center if center is not None else ['']*3),radius,*apex,
        *(norm(center) if center is not None else ['']*3),radius*scale if radius else '',*norm(apex),
        (apex[2]-center[2]-radius)*scale if radius else '']
    for pt in refs:row.extend([norm(pt)[2],(apex[2]-pt[2])*scale,(center[2]-pt[2])*scale if radius else ''])
    return row,[norm(p) for p in planes],None if center is None else norm(center),norm(apex),norm(np.array(refs))
def render(items,file):
    im=Image.new('RGB',(1800,1000),bg);d=ImageDraw.Draw(im)
    label(d,28,20,'眼球纵切    /    鼻尖对齐 · 鼻尖至头顶 = 100     前方 ←',30)
    label(d,28,76,'白色  过眼切片       灰色  鼻梁正中切片       蓝色  眼表       青色  睑部或眼窝       黄色  前极投影',21,muted)
    for j,(title,entry) in enumerate(items):
        data,planes,c,a,refs=entry
        label(d,30+600*j,130,title,25)
        def xy(p):return (round(120+j*600-p[2]*3.12),round(505-p[1]*3.12))
        def dot(p,color,r=4):
            x,y=xy(p);d.ellipse((x-r,y-r,x+r,y+r),color)
        for i in [1,0,*range(3,len(planes)),2]:
            for p,q in planes[i]:
                d.line([xy(p),xy(q)],[fg,'#59687a',blue][i] if i<3 else teal,2 if i!=1 else 1)
        if c is not None:dot(c,blue);d.line([xy(c),xy(a)],blue,1)
        dot(a,gold)
        for p in refs[:3]:dot(p,orange,3)
        label(d,30+600*j,861,'球心深度   '+(f'{-c[2]:.2f}' if c is not None else '缺后壁，无法实测'),22,muted)
        label(d,30+600*j,903,f'眼表前极深度   {-a[2]:.2f}',22,muted)
    label(d,30,958,'橙点为眉弓、鼻梁、面颊表面代理点。双切面分色投影，未包含骨骼。跨版本仅比较归一化比例。',20,muted)
    im.save(out/file)
old=np.fromfile(sys.argv[6],'<f4').reshape(3,101,n,3)[0,0].astype(float)
with (out/'registration.csv').open('w',newline='') as file:
    writer=csv.writer(file)
    writer.writerow('model side unit factor nx ny nz cx cy cz radius ax ay az Cx Cy Cz R Ax Ay Az prominence'.split()+[key+'_'+t for key in ['brow','bridge','cheek','inner','outer'] for t in ['Z','apex_minus','center_minus']])
    for side in [1,-1]:
        items=[]
        for title in ['D87','V13','V14.46']:
            entry=extract(title,side,old)
            items.append((title,entry));writer.writerow(entry[0])
        render(items,'register'+str(side)+'.png')
        items=[]
        for i in [0,2,4]:
            entry=extract('V14.47-'+str(i*25),side,frames[i])
            items.append((f'14.47    /    {25*i}%',entry));writer.writerow(entry[0])
        render(items,'head'+str(side)+'.png')
