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
obs={}
for key,_,uv,sig in inputs(app,base,old):
    p=proj(v,key)
    ok=(ids>=0)&(sig<4)&visible(p,face,ids)
    obs[key]=uv,ok


def clay(a,tri,yaw):
    size=540
    R=matrix(yaw if yaw!=999 else 0,0,0)
    p=(a-[0,0,-24])@R.T*[2.75,-2.75,1]+[270,237,0]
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

D=np.load(dest.parent/'v48/D87.npz')
assert D['times'][0]==1
vs=[];fs=[];offset=0
for j in [22,1,3,12,13,14,15,17,18,19,20]:
    vs.append(D[f'v{j}_0'].astype(float))
    fs.append(D[f'f{j}']+offset)
    offset+=len(vs[-1])
def tip(a):return a[a[:,2].argmax()]
nose=tip(v)
scale=(v[:,1].max()-nose[1])/(vs[0][:,1].max()-tip(vs[0])[1])
d87=(np.vstack(vs)-tip(vs[0]))*scale+nose

ref=clay(d87,np.vstack(fs),999)
orig=clay(v,np.vstack([face,eye]),999)

from scipy.ndimage import gaussian_filter,map_coordinates
def ease(x):
    x=np.clip(x,0,1)
    return x*x*(3-2*x)
def difference(field):
    use=np.isfinite(ref)&np.isfinite(field)
    d=np.zeros_like(field)
    d[use]=np.clip(ref[use]-field[use],-7,7)
    return d
def sample(img):
    return map_coordinates(img,[237-2.75*y,270+2.75*x],order=1,mode='nearest')
x,y,z=v.T
u=abs(x)
mask=ease((u-6)/13)*ease((92-u)/23)*ease((y+43)/23)*ease((60-y)/28)
mask*=ease((z+23)/19)
mask[g['eyes']]=0
d=difference(orig)
target=gaussian_filter(d,14)
target=(target+np.roll(target[:,::-1],1,axis=1))*.5
shift=mask*sample(target)*.44
shift*=ease((z+8)/13)

from scipy.optimize import minimize
from scipy.spatial.distance import cdist
centers=np.array([(i,j) for i in [17,29,42,55,70] for j in [-20,-6,8,22,36]])
B=np.exp(-.5*cdist(np.c_[u,y]/[10,11],centers/[10,11])**2)
B=mask[:,None]*ease((z[:,None]+8)/13)*B

# Per-view upper bounds on first-order change in mean Euclidean error.
rows=[];rhs=[];errors=[];mats=[]
for k in ['07_01','07_02','07_03','07_04','07_06']:
    uv,ok=obs[k]
    for region in ['eyes','nose','brows']:
        use=ok&(group==region)
        a=v[ids[use]]
        p=proj(a,k)[:,:2]
        r=p-uv[use]
        derivative=(proj(a+[0,0,.01],k)[:,:2]-p)*100
        M=derivative[:,:,None]*B[ids[use],None,:]
        unit=r/np.maximum(np.linalg.norm(r,axis=1,keepdims=True),.1)
        rows.append((unit[:,:,None]*M).sum(1).mean(0))
        rhs.append(.015)
        errors.append(r)
        mats.append(M)
samples=(mask>.01)&(z>0)&(~g['eye_sockets'])
H=B[samples].T@B[samples]/samples.sum()+.018*np.eye(len(centers))
b=B[samples].T@shift[samples]/samples.sum()
for M,r in zip(mats,errors):
    A=M.reshape(-1,len(centers))
    H+=.14*A.T@A/len(r)
    b-=.14*A.T@r.ravel()/len(r)
def objective(c):return .5*c@H@c-b@c,H@c-b
def bounds(c):
    return np.array([np.mean(np.linalg.norm(r,axis=1)-np.linalg.norm(r+M@c,axis=1))+.014 for r,M in zip(errors,mats)])
opt=minimize(objective,np.zeros(len(centers)),jac=True,method='SLSQP',
             constraints={'type':'ineq','fun':bounds},bounds=[(-1.6,1.6)]*len(centers),
             options={'maxiter':300,'ftol':1e-9})
assert opt.success,opt.message
shift=B@opt.x
trial=v.copy()
trial[:,2]+=shift
assert np.array_equal(v[g['eyes']],trial[g['eyes']])
train=['07_01','07_02','07_03']
def report(candidate):
    with (dest/'accuracy.csv').open('w',newline='') as fp:
        wr=csv.writer(fp)
        wr.writerow(['view','region','count','studio','previous','new'])
        for k,(uv,ok) in obs.items():
            if k in train:ok=ok&(np.arange(len(ids))%4==1)
            for tag in ['all','globe','brows','eyes','nose','lips','cheeks','jaw','ears','skull']:
                sel=ok&(group==tag if tag!='all' else ~np.isin(group,['interior','skull','ears']))
                if not sel.any():continue
                e=[np.mean(np.linalg.norm(proj(t[ids[sel]],k)[:,:2]-uv[sel],axis=1)) for t in [v46,v,candidate]]
                wr.writerow([k,tag,sel.sum(),*e])
                if tag=='all':print(k,np.round(e,2))
report(trial)
np.savez(dest/'neutral.npz',original=v,fit=trial,f=f,q=q,mm=mm)

print('shift range',shift.min()*mm,shift.max()*mm)
