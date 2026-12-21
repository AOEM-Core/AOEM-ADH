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
obs={}
for key,_,uv,sig in inputs(app,base,old):
    p=proj(v,key)
    ok=(ids>=0)&(sig<4)&visible(p,face,ids)
    obs[key]=uv,ok

def clay(a,k):
    size=504
    p=proj(a,k)
    tri=np.vstack([face,eye])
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
    P=a[tri]@matrix(*cams[k][3:]).T
    fn=np.cross(P[:,1]-P[:,0],P[:,2]-P[:,0])
    np.add.at(norm,tri.ravel(),np.repeat(fn,3,axis=0))
    A,B,C=unit(norm)[tri[idx[take]]].transpose(1,0,2)
    normals=unit(A+(B-A)*u[take,None]+(C-A)*t[take,None])
    normals*=np.where(normals[:,2:]<0,-1,1)
    val=np.clip(128+106*(normals@[-.35,.58,.73]),65,248)
    im=np.full((size,size,3),[45,51,63],dtype='uint8')
    im[y[take],x[take]]=val[:,None]
    return Image.fromarray(im)
def board(variants,keys,path):
    sheet=Image.new('RGB',(504*len(keys),534*len(variants)),'#171b23')
    for j,(label,a) in enumerate(variants):
        for i,k in enumerate(keys):
            im=Image.open(next(refs.glob('*/'+k+'_*.png'))) if a is None else clay(a,k)
            assert im.size==(504,504)
            sheet.paste(im,(504*i,534*j+30))
            pen=ImageDraw.Draw(sheet)
            pen.rectangle((504*i,534*j,504*i+503,534*j+29),fill="#171b23")
            pen.text((504*i+10,534*j+2),label+'     '+k,font=ImageFont.truetype(str(font),17),fill='white')
    sheet.save(dest/path)

from scipy.optimize import least_squares
from scipy.spatial.distance import cdist
def ease(x):
    u=np.clip(x,0,1)
    return u*u*(3-2*u)
train=['07_01','07_02','07_03']
def shapes(a):
    x,y,z=a.T
    u=abs(x)
    centers=np.array([[xx,yy,zz] for xx in [0,40,80,115] for yy in [-137,-94,-48,0,43,88,132] for zz in [9,-66,-154]])
    r=cdist(np.c_[u,y,z]/[31,33,52],centers/[31,33,52])
    w=np.exp(-.5*r*r)
    w=w[:,w.max(0)>.25]
    # Keep globe, socket and rim moving rigidly together.
    ball=ease((49-np.hypot(u-45,y))/20)*ease((z+68)/24)
    ball[g['eyes']|g['eye_sockets']]=1
    w=w*(1-ball[:,None])+ball[:,None]*w[g['eye_exteriors']].mean(0)
    return np.stack([w*np.clip(x[:,None]/26,-1,1),w,w],axis=1)
B=shapes(v)
B[g['eyes'],0]=np.sign(v[g['eyes'],0,None])*np.max(B[g['eyes'],0],axis=0)
L=B.shape[2]
equations=[]
for key in train:
    uv,ok=obs[key]
    use=ok&~np.isin(group,['interior','skull','ears'])&(np.arange(len(ids))%4!=1)
    ii=ids[use]
    co=v[ii]
    p=proj(co,key)[:,:2]
    J=np.stack([(proj(co+.01*d,key)[:,:2]-p)/.01 for d in np.eye(3)],2)
    A=(J[:,:,:,None]*B[ii,None,:,:]).reshape(-1,3*L)
    _,inv,count=np.unique(group[use],return_inverse=True,return_counts=True)
    w=np.repeat(np.sqrt(45/count[inv]),2)
    equations.append((A,(uv[use]-p).ravel(),w))
A,b,wt=[np.concatenate(k) for k in zip(*equations)]
for i in range(5):
    H=A*wt[:,None]
    coef=np.linalg.solve(H.T@H+np.diag(np.repeat([29,38,240],L)),H.T@(b*wt))
    wt=np.concatenate([t[2] for t in equations])/np.sqrt(np.maximum(1,abs(A@coef-b)/3))
delta=(B*coef.reshape(3,L)).sum(2)
delta*=.69
x,y,z=v.T
delta*=ease((y+69)/25)[:,None]
delta[:,2]=0
u=abs(x)
soft=ease((u-26)/20)*ease((106-u)/32)*ease((z+30)/30)*ease((y+69)/17)*ease((-y-19)/20)
delta[:,2]+=soft*3.4
delta[:,2]-=ease((z+12)/23)*ease((85-u)/28)*ease((y-10)/16)*ease((65-y)/29)*1.7
delta[g['eyes']|g['eye_sockets'],2]=0
for sign in (-1,1):
    moving=g['eyes']&(x*sign>0)
    assert np.max(np.ptp(delta[moving],axis=0))<1e-7
trial=v+delta
print('peak mm',mm*np.linalg.norm(delta,axis=1).max())
for s in (-1,1):print('eye',delta[g['eyes']&(s*v[:,0]>0)].mean(0)*mm)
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
board([('V09B',None),('V14.46',v46),('V14.60',v),('V14.62',trial)],['07_02','07_01','07_04'],'review.png')
board([('V09B',None),('V14.62',trial)],['07_02','07_01','07_04'],'pair.png')
