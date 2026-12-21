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

c=study['camera']
W=H=800
def project(a,c):
    yaw,pitch,k,tx,ty=c
    return a@matrix(yaw,pitch,0).T*[k,-k,1]+[tx,ty,0]



def clay(a,tri,yaw,view=c):
    size=max(W,H)
    R=matrix(yaw if yaw!=999 else 0,0,0)
    p=project(a,[yaw,*view[1:]])
    pts=p[tri]
    lo=np.maximum(np.ceil(pts[:,:,:2].min(1)),0).astype(int)
    hi=np.minimum(np.floor(pts[:,:,:2].max(1)),size-1).astype(int)
    dx,dy=np.maximum(0,hi+1-lo).T
    count=dx*dy
    idx=np.repeat(np.arange(len(count)),count)
    j=np.arange(len(idx))-np.repeat(count.cumsum()-count,count)
    x=lo[idx,0]+j%dx[idx]
    y=lo[idx,1]+j//dx[idx]
    b,c,d=pts.transpose(1,0,2)
    e,h=c-b,d-b
    det=e[:,0]*h[:,1]-e[:,1]*h[:,0]
    det[abs(det)<1e-10]=np.nan
    X,Y=x-b[idx,0],y-b[idx,1]
    u=(X*h[idx,1]-Y*h[idx,0])/det[idx]
    t=(Y*e[idx,0]-X*e[idx,1])/det[idx]
    z=b[idx,2]+u*e[idx,2]+t*h[idx,2]
    good=(u>=0)&(t>=0)&(u+t<=1)
    depth=np.full((size,size),-np.inf)
    np.maximum.at(depth,(y[good],x[good]),z[good])
    take=good&(depth[y,x]==z)
    global zbuf
    zbuf=depth
    def unit(a):return a/np.maximum(np.linalg.norm(a,axis=1,keepdims=True),1.e-9)
    norm=np.zeros_like(a)
    P=a[tri]@R.T
    fn=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0])
    np.add.at(norm,tri.ravel(),np.repeat(fn,3,axis=0))
    A,B,C=unit(norm)[tri[idx[take]]].transpose(1,0,2)
    normals=unit(A+(B-A)*u[take,None]+(C-A)*t[take,None])
    normals*=np.where(normals[:,2:]<0,-1,1)
    val=np.clip(128+106*(normals@[-.35,.58,.73]),65,248)
    im=np.full((size,size,3),[45,51,63],dtype='uint8')
    im[y[take],x[take]]=val[:,None]
    return Image.fromarray(im)



board=Image.new("RGB",(1200,700),"#152131")
a2=np.load(dest/'profile.npz')['fit']
for i,a in enumerate((v,a2)):
    for k,yaw in enumerate([52,c[0]]):
        im=clay(a,np.vstack([face,eye]),yaw)
        if k==0:
            p=project(a,[yaw,*c[1:]])
            A=p[q.ravel()];B=p[np.roll(q,1,1).ravel()]
            pen=ImageDraw.Draw(im)
            for u,b in zip(A,B):
                if not (150<u[0]<660 and 140<u[1]<590):continue
                t=np.linspace(u,b,12)
                h,j=np.rint(t[:,:2]).astype(int).T
                visible=t[:,2]>=zbuf[j,h]-.65
                for m in np.where(visible[1:]&visible[:-1])[0]:
                    pen.line([tuple(t[m,:2]),tuple(t[m+1,:2])],fill='#444b58')
        board.paste(im.crop((210,200,610,550)).transpose(Image.Transpose.FLIP_LEFT_RIGHT),(400*k,i*350))
    d=ImageDraw.Draw(board)
    d.rectangle((0,i*350,100,i*350+38),fill='#eeeeee')
    d.text((12,12+i*350),['V14.66','V14.67'][i],font=ImageFont.truetype(str(font),19),fill='#243043')
    for tri,color in [(eye,'#5faaff'),(f[skin&~liner],'#ff796d'),(wall,'#ffffff')]:
        for seg in cut(a,-44,tri):
            if seg[:,2].min()<6:continue
            pts=[(1170-9*p[2],i*350+175-9*p[1]) for p in seg]
            if all(i*350<b<(i+1)*350 for _,b in pts):d.line(pts,fill=color,width=2)
    for seg in cut(a,.01,f[skin]):
        if seg[:,2].min()>17 and abs(seg[:,1]).max()<18:d.line([(1170-9*p[2],i*350+175-9*p[1]) for p in seg],fill='#b39655')
    d.text((825,10+i*350),'x = -44 u',fill='white')
    print('contact max',max(np.linalg.norm(a[r[k,1:16]]-a[r[k,-1:-16:-1]],axis=1).max() for _,r,_ in rings for k in (1,2)))
board.save(dest/'compare.png')
