"""One regularized residual step. Pass source fit.npz, source candidate.ya14, coverage CSV and output studio folder."""
from pathlib import Path
import csv,json,sys,numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import spsolve
src,asset,csvpath,dest=map(Path,sys.argv[1:])
app=dest/'app';fit=np.load(src);v=fit['after'];f=fit['faces'];N=len(v)
views=json.loads((app/'views.json').read_text())['views']
reg=json.loads((app/'registry.json').read_text())
zones=np.array(reg['zones'])
mask=np.fromfile(app/'regions.bin','u1',offset=32)
def camera(key):
 x,y,s,yaw=views[key]['camera'];c,d=np.cos(np.radians(yaw)),np.sin(np.radians(yaw))
 return np.array([x,y]),np.array([[c,0,d],[0,-1,0]])*s/90
rows=[];cols=[];vals=[];rhs=[]
def constrain(ids,weights,axis,target,weight):
 for i,b in zip(ids,weights):
    for j in range(3):
        if axis[j]:
            rows.append(len(rhs));cols.append(3*i+j);vals.append(weight*b*axis[j])
 rhs.append(weight*target)
for r in csv.DictReader(csvpath.open()):
 if r['visible']!='1' or r['editable']!='1' or float(r['sigma'])>=4 or r['group']=='tongue':continue
 i=int(r['packed']);err=float(r['error']);_,P=camera(r['view'])
 w=min(1,2/max(.01,float(r['sigma'])))*min(1,4/max(.01,err))
 for axis,t in zip(P,[float(r['dx']),float(r['dy'])]):constrain([i],[1],axis,t,.6*w)
A,B=f.ravel(),np.roll(f,-1,axis=1).ravel()
for key,data in views.items():
 if not key.startswith('07_'):continue
 origin,P=camera(key);X,Y=(v@P.T+origin).T
 for mark in data['marks']:
    ids=mark[:3];weights=mark[3:6]
    for axis,t in zip(P,np.array(mark[6:8])-origin- P@(np.array(weights)@v[ids])):constrain(ids,weights,axis,t,2.)
 for line,side,goal in data['curve']:
    cut=(Y[A]<=line)&(Y[B]>line);a,b=A[cut],B[cut]
    u=(line-Y[a])/(Y[b]-Y[a]);xx=X[a]+u*(X[b]-X[a]);k=np.argmax(side*xx)
    i,j=a[k],b[k];slope=np.clip((X[j]-X[i])/(Y[j]-Y[i]),-3,3)
    constrain([i,j],[1-u[k],u[k]],P[0]-slope*P[1],np.clip(goal-xx[k],-3,3),2.8 if key=="07_02" else (1.52 if key=="07_05" else 1.55))
H=sp.csr_matrix((vals,(rows,cols)),shape=(len(rhs),3*N))
G=sp.csr_matrix((np.ones(len(A)),(A,B)),shape=(N,N));G=G.maximum(G.T);G.data[:]=1
L=sp.csgraph.laplacian(G)
lock=((mask&1)==0)|(zones!=0)|((mask&24)!=0)
penalty=sp.diags(.12+lock*1e5)+.5*L+2*(L.T@L)
M=H.T@H+sp.kron(penalty,sp.eye(3),format='csr')
delta=spsolve(M,H.T@rhs).reshape(-1,3)
delta[lock]=0
x,y,z=v.T
def ramp(x):
 u=np.clip(x,0,1)
 return u*u*(3-2*u)
eye=ramp((np.abs(np.abs(x)-46)-24)/15)+ramp((np.abs(y+3)-19)/15)+ramp((-z-20)/20)
mouth=ramp((abs(x)-39)/14)+ramp((abs(y+99)-18)/16)+ramp((-z-20)/20)
delta*=np.minimum(1,np.minimum(eye,mouth))[:,None]
# A vertical contour tangent at the ear can switch branches at an integer scanline.
delta[:,1]*=1-ramp((abs(x)-75)/15)*ramp((-z-65)/20)

# Rear silhouette has several nearly tied depth branches at the ear poles.
# Taper a horizontal correction across each competing patch.
taper=ramp((abs(x)-91)/22)*ramp((-z-72)/23)
poles=np.exp(-((y-9)/6)**2)+.57*np.exp(-((y+79)/8)**2)
delta[:,0]-=3.1*np.sign(x)*taper*poles
print('constraints',len(rhs),'peak step',np.linalg.norm(delta,axis=1).max())
doc=json.loads(asset.read_text())
alpha=float(sys.argv[5]) if len(sys.argv)>5 else .55
for i,row in enumerate(doc['Offsets']):
 assert i==row[0]
 row[1:]=(np.array(row[1:])+alpha*delta[i]).tolist()
out=v+alpha*delta
assert np.isfinite(out).all()
np.savez(dest/'fit.npz',before=fit['before'],after=out,faces=f,source=v)
(app/'Characters/candidate.ya14').write_text(json.dumps(doc))
