from pathlib import Path
import sys,numpy as np
from PIL import Image,ImageDraw,ImageFont
def matrix(yaw,pitch,roll):
    c=np.cos(np.radians(yaw));s=np.sin(np.radians(yaw))
    return np.array([[c,0,s],[0,1,0],[-s,0,c]])
def project(a,c):
    yaw,pitch,k,tx,ty=c
    return a@matrix(yaw,pitch,0).T*[k,-k,1]+[tx,ty,0]

def clay(a,tri,yaw,view=None):
    size=W
    R=matrix(yaw if yaw!=999 else 0,0,0)
    p=project(a,[yaw,*view[1:]])
    pts=p[tri]
    lo=np.maximum(np.ceil(pts[:,:,:2].min(1)),0).astype(int)
    hi=np.minimum(np.floor(pts[:,:,:2].max(1)),[W-1,H-1]).astype(int)
    hi[:,1]=np.minimum(hi[:,1],H-1)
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
    depth=np.full((H,W),-np.inf)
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
    im=np.full((H,W,3),[216,216,236],dtype='uint8')
    im[y[take],x[take]]=val[:,None]
    return Image.fromarray(im)


source,trial,out,font=map(Path,sys.argv[1:5])
label=sys.argv[5]
revision=sys.argv[6] if len(sys.argv)>6 else "V14.72"
base=np.load(source)
new=np.load(trial)
charts=new['charts']
Q=new['q']
T=np.vstack([Q[:,[0,1,2]],Q[:,[0,2,3]],new['extra']])
def view(data,yaw,center,rate,W0,H0,mode=True):
    global W,H
    W,H=W0*2,H0*2
    m=data['world_mm']-center
    cam=[yaw,0,rate*2,W/2,H/2]
    im=clay(m,T,yaw,cam)
    p=project(m,cam)
    d=ImageDraw.Draw(im)
    def lines(edges,color,width):
        A=p[edges[:,0]];B=p[edges[:,1]]
        keep=(np.maximum(A,B)[:,:2]>0).all(1)&(np.minimum(A,B)[:,:2]<[W,H]).all(1)
        t=np.linspace(A[keep],B[keep],12,axis=1)
        h,j=np.rint(t[:,:,:2]).astype(int).transpose(2,0,1)
        visible=(h>=0)&(j>=0)&(h<W)&(j<H)&(t[:,:,2]>=zbuf[j.clip(0,H-1),h.clip(0,W-1)]-.10)
        for i in np.where(visible.any(1))[0]:
            lo=np.argmax(visible[i]);hi=11-np.argmax(visible[i,::-1])
            if hi>lo:d.line([tuple(t[i,lo,:2]),tuple(t[i,hi,:2])],fill=color,width=width)
    if mode:
        lines(data['cage'],'#535867',2 if rate>8 else 1)
        if mode=='plain':return im.resize((W0,H0),Image.Resampling.LANCZOS)
        for grid,colour in ((charts,'#018c93'),):
            for mesh in grid:
                for r in (8,4,0):
                    row=mesh[r,11:65]
                    lines(np.stack([row[:-1],row[1:]],1),('#eb751e' if r else colour),(5 if not r else 3) if rate>8 else 2)
    return im.resize((W0,H0),Image.Resampling.LANCZOS)


def write(frame):
    g=ImageDraw.Draw(frame)
    def text(x,y,t,size=22,colour='#eaf1fd',anchor='lt'):
        g.text((x,y),t,font=ImageFont.truetype(str(font),size),fill=colour,anchor=anchor)
    return text


def pair():
    frame=Image.new('RGB',(1536,1054),'#132032')
    txt=write(frame)
    txt(24,22,'闭眼布线    /    '+label,30)
    txt(1508,25,'青色   上睑外缘         橙色   上睑两排支撑线',20,'#bcd3e4','rt')
    for i,(data,title) in enumerate(((base,label),(new,revision))):
        y=76+i*488
        txt(24,y,title,21)
        txt(744,y,'正面',19,'#bfd6ea','rt')
        txt(1508,y,'45°',19,'#bfd6ea','rt')
        for j,angle in enumerate((0,-45)):
            frame.paste(view(data,angle,[27,-4.9,81],18.1,766,430),(770*j,y+39))
    frame.save(out/'pair.png')


def all_views():
    both=Image.new('RGB',(1560,968),'#132032')
    txt=write(both)
    for i,(data,title) in enumerate(((base,label),(new,revision))):
        y=i*484
        txt(22,y+19,title,22)
        both.paste(view(data,0,[0,-3.8,82],14,1560,424),(0,y+60))
    both.save(out/'eyes.png')
    panels=Image.new('RGB',(1584,650),'#132032')
    txt=write(panels)
    txt(22,20,revision+'    ·    闭眼白模',25)
    for i,yaw in enumerate((0,-45,-90)):
        panels.paste(view(new,yaw,[27,-4.5,81],9.1,526,580,False),(529*i,70))
    panels.save(out/'clay.png')
    sheet=Image.new('RGB',(1536,1024))
    center=new['tip']-new['mm']*(new['origin']+[0,3/1.04,109])
    for i,yaw in enumerate([-45,0,45,-90,180,90]):
        sheet.paste(view(new,yaw,center,1.04/new['mm'],512,512),(512*(i%3),512*(i//3)))
    sheet.save(out/'six.png')



def side():
    w,h=602,452
    angles=[-55,-73,-90]
    for mode,suffix in ((True,"side"),("plain","plain")):
        sheet=Image.new("RGB",(3*w+4,2*h+150),"#142133")
        txt=write(sheet)
        for j,angle in enumerate(angles):
            for i,(data,name) in enumerate(((base,label),(new,revision))):
                y=i*(h+50)
                txt(16+j*(w+2),y+15,name,20)
                txt(w-12+j*(w+2),y+15,str(-angle)+"°",20,"#b9d9ec","rt")
                sheet.paste(view(data,angle,[30,-3,78],16,w,h,mode),(j*(w+2),y+50))
        txt(16,2*h+116,"鼻尖方向  ←      同机位正交投影     /     "+("青色   上睑外缘       橙色   同侧上方两排支撑边" if mode is True else "原控制笼在实际表面上的走向    ·    隐藏标记"),19)
        sheet.save(out/(suffix+".png"))

if __name__=='__main__':
    side()
    if '--all' in sys.argv:
        pair()
        all_views()
