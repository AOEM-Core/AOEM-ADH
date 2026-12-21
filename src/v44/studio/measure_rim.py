import numpy as np,json
from pathlib import Path
import sys
root=Path(sys.argv[1])
fit=np.load(root/'fit.npz')
v=fit['after'];f=fit['faces'];cfg=json.load(open(root/'app/views.json'))['views']
A,B=f.ravel(),np.roll(f,-1,axis=1).ravel()
def scan(v,key):
 item=cfg[key];x,y,s,yaw=item['camera'];c,d=np.cos(np.radians(yaw)),np.sin(np.radians(yaw))
 X=x+(v[:,0]*c+v[:,2]*d)*s/90;Y=y-v[:,1]*s/90
 for line,side,goal in item['curve']:
  mask=(Y[A]<=line)&(Y[B]>line);a,b=A[mask],B[mask]
  u=(line-Y[a])/(Y[b]-Y[a]);xx=X[a]+u*(X[b]-X[a]);k=np.argmax(side*xx)
  yield line,side,goal,xx[k],a[k],b[k],u[k],(xx[k]-goal)*side

from scipy.spatial import cKDTree
def densify(path):
 out=[]
 for s,e in zip(path,path[1:]):
  out.extend(np.linspace(s,e,max(2,int(np.ceil(np.linalg.norm(s-e)*4))),endpoint=False))
 return np.array(out+[path[-1]])
def measure(v,key):
 rows=np.array(list(scan(v,key)))
 stats=[]
 for side in [-1,1]:
  t=rows[rows[:,1]==side]
  src=densify(t[:,[0,2]]);dst=densify(t[:,[0,3]])
  stats.extend(cKDTree(src).query(dst)[0]);stats.extend(cKDTree(dst).query(src)[0])
 h=abs(rows[:,-1])
 return np.round([h.mean(),np.percentile(h,95),h.max(),np.mean(stats),np.percentile(stats,95),max(stats)],4)
for name in [root/'app']+list(map(Path,sys.argv[2:])):
 candidate=v if name==root/'app' else np.load(name/'fit.npz')['after']
 print(name)
 for key in cfg:
  if key.startswith('07_'):print(key,measure(candidate,key))
