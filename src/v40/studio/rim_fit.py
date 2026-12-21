"""Joint fixed-camera silhouette refinement on a matching v4 crop.
Pass the reference studio folder and a separate destination app folder.
No vertex lookup table, photo data or template is bundled.
"""
import sys,json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.sparse import csr_matrix
src,out=map(Path,sys.argv[1:3]);weight=float(sys.argv[3]) if len(sys.argv)>3 else 1.
assert out.resolve()!=(src/'app').resolve()
assert (out/'YA14.bin').read_bytes()==(src/'app/YA14.bin').read_bytes()
fit=np.load(src/'fit.npz');v=fit['after'];tri=fit['faces']
doc=json.loads((src/'app/Characters/candidate.ya14').read_text())
views=json.loads((src/'app/views.json').read_text())['views']
x,y,z=v.T
def ramp(t):
 s=np.clip(t,0,1);return s*s*(3-2*s)
# Horizontal shifts only. Keep vertical coordinates and facial landmarks fixed.
window=ramp((abs(x)-83)/18)*ramp((-z-68)/28)*ramp((z+191)/28)
basis=[]
for sign in (-1,1):
 for pole in (-78,9):
  for h in (-15,-7,-3,0,3,7,15):
   for radius in ((94,110,126) if pole<0 else (113,130,146)):
    b=window*np.exp(-.5*((x-sign*radius)/11)**2-.5*((y-pole-h)/(6 if abs(h)>=7 else 3.5))**2)
    b[b<1.e-6]=0
    if b.max()>.04:basis.append(b)
B=csr_matrix(np.array(basis).T)
A,C=tri.ravel(),np.roll(tri,-1,axis=1).ravel()
edges=np.unique(np.sort(np.stack([A,C],1),axis=1),axis=0)
i,j=edges.T
length=np.maximum(1.e-4,np.linalg.norm(v[i]-v[j],axis=1))
D=(B[i]-B[j]).multiply(1/length[:,None]).tocsr()
D=D[np.diff(D.indptr)>0]
# Preserve all branches of the contour near a projected extremum.
lines=[];blocks=[];ends=[];angles=[];groups=[]
for key,t in views.items():
 if not key.startswith('07_'):continue
 cx,cy,s,yaw=t['camera']
 c=np.cos(np.radians(yaw))*s/90;d=np.sin(np.radians(yaw))*s/90
 if abs(c)<1e-6:continue
 Y=cy-y*s/90
 X=cx+x*c+z*d
 for line,side,goal in t['curve']:
  if min(abs((cy-line)*90/s-h) for h in (9,-78))>31:continue
  cut=(Y[A]<=line)&(Y[C]>line)
  a,b=A[cut],C[cut];u=(line-Y[a])/(Y[b]-Y[a])
  px=side*(X[a]*(1-u)+X[b]*u-goal);keep=px>px.max()-15
  blocks.extend(px[keep]);ends.append(len(blocks))
  angles.extend([side*c]*keep.sum());groups.append(key)
  lines.extend(zip(a[keep],b[keep],u[keep]))
a,b,u=np.array(lines).T
H=(B[a.astype(int)].multiply((1-u)[:,None])+B[b.astype(int)].multiply(u[:,None])).multiply(np.array(angles)[:,None]).tocsr()
start=np.r_[0,ends[:-1]];group=np.repeat(np.arange(len(ends)),np.diff(np.r_[0,ends]))
blocks=np.array(blocks);angles=np.array(angles)
W=np.array([2.5 if k=='07_02' else 2.01 if k=='07_05' else 1. for k in groups])
limits=np.array([7.75 if k=='07_02' else 4.96 if k=='07_01' else 6.45 if k=='07_03' else 9. for k in groups])
cost=np.array([25 if k!='07_05' else 1.78 for k in groups])
def evaluate(theta,show=False):
 x,z=theta.reshape(2,-1)
 g=blocks+H@x+Hz@z
 residual=np.maximum.reduceat(g,start)
 if show:
  for key in sorted(set(groups)):
   r=abs(residual[np.array(groups)==key])
   print(key,'pole band mean, max',round(r.mean(),4),round(r.max(),4))
 # Robust mean, with extra cost for residuals above the desired error band.
 den=np.sqrt(residual**2+.1)
 tail=np.maximum(0,abs(residual)-limits)
 loss=W@den+weight*np.sum(cost*tail**2)
 grad=W*residual/den+weight*2*cost*tail*np.sign(residual)
 winners=g==residual[group]
 r=winners*(grad/np.add.reduceat(winners.astype(float),start))[group]
 dx,dz=D@x,D@z
 # Penalize shear using the full vector difference across each edge.
 strain=np.sqrt(dx*dx+dz*dz+1e-12)
 hinge=np.maximum(0,strain-.25)
 loss+=np.sum(.045*strain**2+12*hinge**2)+.035*(theta@theta)
 penalty=.09+24*hinge/strain
 return loss,np.r_[H.T@r+D.T@(dx*penalty),Hz.T@r+D.T@(dz*penalty)]+.07*theta
ratio={k:np.tan(np.radians(views[k]['camera'][3])) for k in set(groups)}
Hz=H.multiply(np.array([ratio[k] for k in groups])[group,None]).tocsr()
zero=np.zeros(B.shape[1]*2)
evaluate(zero,True)
opt=minimize(evaluate,zero,jac=True,method='L-BFGS-B',bounds=[(-5,5)]*len(zero),options=dict(maxiter=450,ftol=1.e-10))
print('iterations',opt.nit,opt.message)
evaluate(opt.x,True)
dx,dz=opt.x.reshape(2,-1);delta=np.stack([B@dx,np.zeros(len(v)),B@dz],1)
result=v+delta
def normals(p):
 a,b,c=p[tri].transpose(1,0,2);return np.cross(b-a,c-a)
p,q=normals(v),normals(result)
area=np.linalg.norm(q,axis=1)/np.linalg.norm(p,axis=1)
print('peak shift',np.linalg.norm(delta,axis=1).max(),'area',area.min(),area.max(),'flips',sum((p*q).sum(1)<=0))
assert np.isfinite(result).all() and np.all((p*q).sum(1)>0)
for i,row in enumerate(doc['Offsets']):
 assert i==row[0]
 row[1:]=(np.asarray(row[1:])+delta[i]).tolist()
np.savez(out/'fit.npz',before=fit['before'],after=result,source=v,faces=tri)
(out/'Characters/candidate.ya14').write_text(json.dumps(doc))
