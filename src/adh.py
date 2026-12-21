import numpy as np,json,hashlib
from pathlib import Path
p=Path(__file__).resolve().parents[1]/'private'
def load_character(path=p/'YA-DNA.json'):
 meta=json.loads(path.read_text());f=path.parent/meta['binary']
 with open(f,'rb') as stream:
  if hashlib.file_digest(stream,'sha256').hexdigest()!=meta['sha256']: raise ValueError('DNA integrity')
 for name,sha in meta.get('local_hashes',{}).items():
  with open(path.parent/name,'rb') as stream:
   if hashlib.file_digest(stream,'sha256').hexdigest()!=sha:raise ValueError('local layer integrity')
 with np.load(f) as z:q=dict(z)
 h=hashlib.sha256(np.r_[np.full(len(q['F']),4,'i'),q['F'].ravel()].astype('<i4').tobytes()).hexdigest()
 if h!=meta['topology'] or h!='c6ba4b9356b5bccb7b7c40c7add00ef90db4a7071f3f5e161d8fe9f70501ef74':raise ValueError('topology')
 if (path.parent/'trial.npz').exists():
  with np.load(path.parent/'trial.npz') as tr:q.update(dict(tr))
 if (path.parent/'lower.npy').exists():q['lower']=np.load(path.parent/'lower.npy')
 for a in q.values():a.flags.writeable=False
 from types import MappingProxyType
 return MappingProxyType(q)
def map_controls(source,sample,calibration=None):
 if source=='manual':return dict(sample),1
 if source=='xr68':
  z=np.asarray(sample)
  if z.shape!=(68,) or not np.isfinite(z).all():raise ValueError('XR')
  return dict(blinkL=np.clip(z[12],0,1),blinkR=np.clip(z[13],0,1),yaw=20*np.clip(np.mean(z[16:18]-z[18:20]),-1,1),pitch=np.clip(12*np.mean(z[20:22])-16*np.mean(z[14:16]),-16,12)),None
 if source=='expr383':
  b=float(np.clip((sample-calibration['neutral'])@calibration['decoder'],0,1))
  return dict(blinkL=b,blinkR=b),None
 raise ValueError('unknown input')
def weights(blink,yaw,pitch):
 t=blink*8;i=min(7,int(t));a=abs(yaw)/20;b=abs(pitch)/(12 if pitch>0 else 16)
 if a+b>1:raise ValueError('outside calibrated diamond')
 return [(k*9+j,w*l) for k,w in [(0,1-a-b),(1 if yaw>0 else 2,a),(3 if pitch>0 else 4,b)] for j,l in [(i,i+1-t),(i+1,t-i)] if w*l]
def evaluate(q,controls,lod=0,options='B',surface=False):
 if lod!=0 or options not in ('A','B','C','D','E','F'):raise ValueError
 z=dict(blinkL=0,blinkR=0,yaw=0,pitch=0,mouth=np.zeros(6))
 if controls.keys()-z.keys():raise ValueError('unknown control')
 z.update(controls);w=np.asarray(z['mouth']);u=np.array([z[k] for k in ['blinkR','blinkL','yaw','pitch']])
 if w.shape!=(6,) or not np.isfinite(np.r_[w,u]).all() or min(w)<0 or w.sum()>1.000001 or min(u[:2])<0 or max(u[:2])>1:raise ValueError
 v=q['V'].copy();ix=q['ix'];R=[]
 for j,b in enumerate(u[:2]):
  terms=weights(b,*u[2:]);sel=(q['V'][ix,0]>0)==bool(j)
  if u.any():
   delta=sum(a*q['eyes'][k] for k,a in terms)
   if options=='C':delta+=sum(a*q['corr'][k] for k,a in terms)*min(1,b*4+abs(u[2])/20+abs(u[3])/12)
   v[ix[sel]]+=delta[sel]
  R.append(terms)
 y,x=np.radians(u[2:]*[1,-1]);c,s=np.cos,np.sin
 mat=np.array([[c(y),0,s(y)],[0,1,0],[-s(y),0,c(y)]])@np.array([[1,0,0],[0,c(x),-s(x)],[0,s(x),c(x)]])
 oral=None
 if options!='A' and w.any():
  v+=sum(a*q['M' if options in ('D','E','F') else 'mouth'][k] for k,a in enumerate(w) if a)
  oral=q['oral'][0]+sum(a*(q['oral'][k]-q['oral'][0]) for k,a in enumerate(w) if a)
  if options in ('D','E','F'):oral[:,2]-=4
  if options=='F':
   v-=.22*w[4]*q['M'][4]
   v+=w[5]*q['lower'][:,None]*[0,1.3,-3.4]
  if options in ('E','F'):
   for idx in np.split(np.where(q['ids']==4)[0],2):
    y0=q['oral'][0,idx,1]
    r=np.clip((y0-753.3)/3 if y0.mean()>750 else (744.9-y0)/3.3,0,1)
    oral[idx,2]-=r*r*(3-2*r)*(1.35 if y0.mean()>750 else 2.45)
  if options in ('C','D','E','F'):
   X,Y,Z=q['V'].T;close=w[0]*.36
   v[:,1]+=close*np.exp(-(X/12)**4-((Y-749.3)/2.7)**2-((Z-91.5)/3)**2)*np.tanh((749.3-Y)/.16)
 out=dict(ot=q['ot'][q['ids'][q['ot'][:,0]]!=7] if options in ('D','E','F') else q['ot'],v=v,eyes=[q['globe']@mat.T+C for C in q['centres']],rotation=mat,oral=oral,weights=R,material={'closure':u[:2].tolist()})
 if surface:
  a,b,d=v[q['T']].transpose(1,0,2);N=np.zeros_like(v)
  np.add.at(N,q['T'].ravel(),np.cross(b-a,d-a).repeat(3,0));N/=np.maximum(1e-12,np.linalg.norm(N,axis=1,keepdims=True))
  out.update(normals=N,triangles=q['T'])
 return out
