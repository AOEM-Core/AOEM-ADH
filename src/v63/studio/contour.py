"""Neutral geometry only. Inputs and calibrated camera tables are local."""
from pathlib import Path
import sys,numpy as np,csv,json
from PIL import Image,ImageDraw,ImageFont
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera,load,inputs,visible,matrix
app,sel,model,old,font,_,_,refs,dest=map(Path,sys.argv[1:10])
base=model.parent.parent
v46,face,eye,g,group,ids=load(app,base,sel)
mm=json.loads((old/'scale.json').read_text())['model_mm_per_u']
study=np.load(dest.parent/'v62/neutral.npz')
v=study['fit']
q=study['q']
f=study['f']
cams={r['view']:np.array([float(r[k]) for k in ['cx','cy','scale','yaw','pitch','roll']]) for r in csv.DictReader((dest.parent/'v50/camera.csv').open()) if float(r['mm'])==2000}
def proj(a,k):return camera(a,cams[k],mm/2000)

from scipy.optimize import least_squares
from scipy.ndimage import maximum_filter1d
a=np.fromfile(app/'dense.raw','<f4').reshape(3,101,len(v),3)[0,-1].astype(float)
image=np.array(Image.open(sys.argv[10]).convert('RGB'),float)
H,W=image.shape[:2]
r,gc,b=image.transpose(2,0,1)
red=(r>gc+55)&(r>b+45)
green=(gc>r+45)&(gc>b+30)
def path(mask):
    y,x=np.where(mask)
    return np.c_[x,y]
def project(a,c):
    yaw,pitch,k,tx,ty=c
    return a@matrix(yaw,pitch,0).T*[k,-k,1]+[tx,ty,0]
outline=np.where((r>84)&(abs(r-gc)<15)&(abs(r-b)<15),np.arange(W),0).max(1)
ch=json.loads((app/'socket.json').read_text())['chart']
seam=np.array(ch[1][4][1])[(-np.arange(1,16))%40]
def silhouette(p):
    P=p[face]
    P=P[P[:,:,0].max(1)>W*.58]
    a=P.reshape(-1,3)
    b=np.roll(P,1,axis=1).reshape(-1,3)
    y=np.maximum(0,np.ceil(np.minimum(a[:,1],b[:,1]))).astype(int)
    n=np.maximum(0,np.minimum(H,np.ceil(np.maximum(a[:,1],b[:,1]))).astype(int)-y)
    ix=np.repeat(np.arange(len(n)),n)
    yy=y[ix]+np.arange(len(ix))-(n.cumsum()-n)[ix]
    xx=a[ix,0]+(b[ix,0]-a[ix,0])*(yy-a[ix,1])/(b[ix,1]-a[ix,1])
    res=np.zeros(H)
    np.maximum.at(res,yy,xx)
    return res
def fit():
    pick=np.flatnonzero((outline>W*.59)&~red.any(1))[::6]
    gx,gy=path(green).T
    ends=np.array([[gx.min(),np.median(gy[gx<gx.min()+5])],[np.median(gx[abs(gy-H*.49)<4]),H*.49]])
    def err(c):
        p=project(a,c)
        return np.r_[silhouette(p)[pick]-outline[pick],2*(p[seam[[0,-1]],:2]-ends).ravel()]
    c=least_squares(err,[70,0,3.7,450,341],bounds=([52,-18,2,340,245],[97,18,6,550,440]),loss='soft_l1',f_scale=4).x
    print('camera',c,'median contour error',np.median(abs(err(c)[:-4])))

    return c
c=fit()

def ease(t):
    t=np.clip(t,0,1)
    return t*t*(3-2*t)
x,y,z=a.T
u=abs(x)
rx=(u-44.8)
ry=y-.9
rz=z+20
radius=np.sqrt(rx**2+ry**2+rz**2)
# Extend the support radially beyond the eye and ease into the facial surface.
weight=ease((63-radius)/36)
weight*=ease((u-4)/16)*ease((y+48)/24)*ease((108-u)/36)
weight[g['eyes']]=1
rxp,ryp=path(red).T
y0=np.median(project(a,c)[seam,1])
target_x=np.median(rxp[(abs(ryp-y0)<5)&(rxp>rxp.max()-.035*W)])
amt=(target_x-project(a,c)[seam,0].max())/(c[2]*np.sin(np.deg2rad(c[0])))
print('target',target_x,amt)
delta=amt*weight
# Fair the exposed surface across brow and cheek shoulders.
external=np.zeros(len(a),bool)
external[face]=True
external[g['eyes']|g['eye_sockets']]=False
support=ease((u-4)/22)*ease((96-u)/36)*ease((y+53)/27)*ease((58-y)/24)*ease((z+6)/13)
goal=24.4-.0045*(u-39)**2-.0025*(y-6)**2-6*ease((-y-10)/15)
influence=support*ease((z-3)/6)*.48
delta+=influence*(goal-z-delta)
delta-=1.1*ease((y-13)/9)*ease((48-y)/18)*ease((z-3)/8)*ease((u-17)/14)*ease((79-u)/22)
delta[g['eyes']]=amt
# Project onto orientation half-spaces with a fixed globe.
for step in range(70):
    T=a[f]
    N=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0])
    E=np.roll(T,1,axis=1)-np.roll(T,-1,axis=1)
    grad=E[:,:,1]*N[:,None,0]-E[:,:,0]*N[:,None,1]
    deficit=-(delta[f]*grad).sum(1)-.59*(N*N).sum(1)
    bad=np.flatnonzero(deficit>1e-9)
    if not len(bad):break
    for j in bad:
        w=grad[j]*(~g['eyes'][f[j]])
        violation=-delta[f[j]]@grad[j]-.59*(N[j]@N[j])
        if violation>0:delta[f[j]]+=w*violation/(w@w)
assert np.all(delta[g['eyes']]==amt)
candidate=a.copy()
candidate[:,2]+=delta
print('delta',delta[seam].round(1))
print('projected',project(candidate,c)[seam,0].max())
np.savez(dest/'profile.npz',original=a,fit=candidate,q=q,f=f,mm=mm,camera=c)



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
    if yaw==999:return depth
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


board=Image.new('RGB',(1350,600),'#151a22')
for i,(tag,mesh,yaw) in enumerate([('Studio 46',a,c[0]),('63',candidate,c[0]),('63',candidate,57)]):
    img=clay(mesh,np.vstack([face,eye]),yaw).crop((220,135,670,685))
    board.paste(img,(450*i,50))
    ImageDraw.Draw(board).text((450*i+16,10),f'{tag}     {yaw:.1f}°',font=ImageFont.truetype(str(font),21),fill='white')
board.save(dest/'profile.png')
overlay=Image.new('RGB',(1350,600),'#151a22')
for i,(tag,mesh,color,points) in enumerate([('46',a,'#5bc889',green),('63',candidate,'#cf293e',red),('63',candidate,None,None)]):
    img=clay(mesh,np.vstack([face,eye]),c[0]).crop((220,135,670,685))
    if color:
        pen=ImageDraw.Draw(img)
        for X,Y in path(points):pen.point((int(X)-220,int(Y)-135),color)
    overlay.paste(img,(450*i,50))
    ImageDraw.Draw(overlay).text((450*i+16,10),['46   原轮廓','63   红线对照','63   无标注'][i],font=ImageFont.truetype(str(font),21),fill='white')
overlay.save(dest/'overlay.png')

def cut(mesh,x):
    U=mesh[face]
    V=np.roll(U,1,axis=1)
    mask=(U[:,:,0]>x)!=(V[:,:,0]>x)
    u,b=U[mask],V[mask]
    return (u+(b-u)*((x-u[:,0])/(b[:,0]-u[:,0]))[:,None]).reshape(-1,2,3)
def depth(seg,y):
    l,h=seg.transpose(1,0,2)
    ok=(l[:,1]>y)!=(h[:,1]>y)
    l,h=l[ok],h[ok]
    return np.max(l[:,2]+(h[:,2]-l[:,2])*(y-l[:,1])/(h[:,1]-l[:,1]))
with (dest/'levels.csv').open('w',newline='') as fp:
    wr=csv.writer(fp)
    wr.writerow(['version','x','brow','lid','difference'])
    for tag,m in [(46,a),(63,candidate)]:
        for x0 in [-52,-44,-36,36,44,52]:
            seg=cut(m,x0)
            brow=max(depth(seg,h) for h in np.linspace(19,30,30))
            lid=depth(seg,-9)
            wr.writerow([tag,x0,brow,lid,brow-lid])
            print(tag,x0,round(brow,1),round(lid,1),round(brow-lid,1))
