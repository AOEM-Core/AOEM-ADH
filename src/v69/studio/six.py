from pathlib import Path
import sys,numpy as np
from PIL import Image,ImageDraw
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('dest',type=Path)
parser.add_argument('--input',type=Path)
parser.add_argument('--clay',action='store_true')
arg=parser.parse_args()
dest=arg.dest
dest.mkdir(exist_ok=True,parents=True)
def matrix(yaw,pitch,roll):
    c=np.cos(np.radians(yaw));s=np.sin(np.radians(yaw))
    return np.array([[c,0,s],[0,1,0],[-s,0,c]])
def project(a,c):
    yaw,pitch,k,tx,ty=c
    return a@matrix(yaw,pitch,0).T*[k,-k,1]+[tx,ty,0]

def clay(a,tri,yaw,view=None):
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
    val=np.clip(163+83*(normals@[-.35,.58,.73]),65,248)
    im=np.full((size,size,3),[216,216,236],dtype='uint8')
    im[y[take],x[take]]=val[:,None]
    return Image.fromarray(im)

a=np.load(arg.input or dest/'patch.npz', allow_pickle=False)
m=a['fit'].copy()
Q=a['q']
T=np.vstack([Q[:,[0,1,2]],Q[:,[0,2,3]]])
if 'extra' in a:T=np.vstack([T,a['extra']])
def plot(yaw,rate,size,tx,ty,mode):
    global W,H
    W=H=size
    view=[yaw,0,rate,tx,ty]
    im=clay(m,T,yaw,view)
    p=project(m,view)
    d=ImageDraw.Draw(im)
    def lines(edges,color,width):
        A=p[edges[:,0]];B=p[edges[:,1]]
        t=np.linspace(A,B,20,axis=1)
        h,j=np.rint(t[:,:,:2]).astype(int).transpose(2,0,1)
        visible=(h>=0)&(j>=0)&(h<W)&(j<W)&(t[:,:,2]>=zbuf[j.clip(0,W-1),h.clip(0,W-1)]-.65)
        idx=np.where(visible.any(1))[0]
        for i in idx:
            lo=np.argmax(visible[i]);hi=19-np.argmax(visible[i,::-1])
            if hi>lo:d.line([tuple(t[i,lo,:2]),tuple(t[i,hi,:2])],fill=color,width=width)
    if mode and 'cage' in a:
        lines(a['cage'],'#676875',1)
    elif mode:
        ed=np.column_stack([Q.ravel(),np.roll(Q,1,1).ravel()])
        lines(ed[ed[:,0]<ed[:,1]],'#676875',1)
        for r in a['rows']:
            for k in (0,1,2):
                row=r[k,2:19]
                lines(np.column_stack([row[:-1],row[1:]]),'#017985' if k==0 else '#d07433',2)
    return im
board=Image.new('RGB',(1536,1024))
m[:,2]+=109
for i,yaw in enumerate([-45,0,45,-90,180,90]):
    im=plot(yaw,2.08,1024,512,518,not arg.clay)
    board.paste(im.resize((512,512),Image.Resampling.LANCZOS),(i%3*512,i//3*512))
board.save(dest/('clay.png' if arg.clay else 'six.png'))
