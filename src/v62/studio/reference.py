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
study=np.load(dest.parent/'v60/study.npz')
v=study['after'][0]
q=study['q']
f=study['f']
cams={r['view']:np.array([float(r[k]) for k in ['cx','cy','scale','yaw','pitch','roll']]) for r in csv.DictReader((dest.parent/'v50/camera.csv').open()) if float(r['mm'])==2000}
def proj(a,k):return camera(a,cams[k],mm/2000)

def clay(a,tri,yaw):
    size=540
    R=matrix(yaw,0,0)
    p=(a-[0,0,-24])@R.T*[4.1,-4.1,1]+[270,237,0]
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

D=np.load(dest.parent/'v48/D87.npz')
assert D['times'][7]==34
vs=[];fs=[];offset=0
for j in [22,1,3,12,13,14,15,17,18,19,20]:
    vs.append(D[f'v{j}_7'].astype(float))
    fs.append(D[f'f{j}']+offset)
    offset+=len(vs[-1])
def tip(a):return a[a[:,2].argmax()]
nose=tip(v)
scale=(v[:,1].max()-nose[1])/(vs[0][:,1].max()-tip(vs[0])[1])
d87=(np.vstack(vs)-tip(vs[0]))*scale+nose
studio=np.fromfile(app/'dense.raw','<f4').reshape(3,101,len(v),3)[0,-1].astype(float)
sheet=Image.new('RGB',(1620,864),'#121823')
for row,(tag,a,tri) in enumerate([('D87   F34',d87,np.vstack(fs)),('Studio   14.46',studio,np.vstack([face,eye]))]):
    for col,yaw in enumerate([0,41,73]):
        img=clay(a,tri,yaw)
        sheet.paste(img.crop((0,62,540,450)),(540*col,row*432+44))
        ImageDraw.Draw(sheet).text((540*col+15,row*432+7),tag+f'    /    {yaw}°',font=ImageFont.truetype(str(font),21),fill='white')
sheet.save(dest/'closed-reference.png')

def sample(a,tri):
    pts=a[tri]
    results=[]
    for side in [-1,1]:
        for x in [30,36,44,52,60]:
            t=pts
            sel=t[:,:,0]>side*x
            t=t[sel.any(1)&~sel.all(1)]
            b=np.roll(t,1,axis=1)
            m=(t[:,:,0]>side*x)!=(b[:,:,0]>side*x)
            l,h=t[m],b[m]
            u=(l+(h-l)*((side*x-l[:,0])/(h[:,0]-l[:,0]))[:,None]).reshape(-1,2,3)
            for y in [-10,-4,2,8,14,20,26]:
                ok=(u[:,0,1]>y)!=(u[:,1,1]>y)
                l,h=u[ok,0],u[ok,1]
                z=np.max(l[:,2]+(h[:,2]-l[:,2])*(y-l[:,1])/(h[:,1]-l[:,1]))
                results.append([side*x,y,z])
    return np.array(results)
d=sample(d87,np.vstack(fs))
s=sample(studio,np.vstack([face,eye]))
np.savetxt(dest/'depth.csv',np.c_[d,s[:,2],d[:,2]-s[:,2]],delimiter=',',header='x,y,reference,studio,reference_minus_studio',comments='')
print((d[:,2]-s[:,2]).reshape(10,7).round(1))
