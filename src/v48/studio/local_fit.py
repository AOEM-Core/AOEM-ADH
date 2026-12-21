"""Fit a compact, smooth 3D displacement field to calibrated barycentric landmarks.
Usage: local_fit.py SOURCE_STUDIO OUTPUT_APP [brow eye nose lip]
"""
import numpy as np,sys,json
from pathlib import Path
from scipy.spatial.distance import cdist
src,out=map(Path,sys.argv[1:3])
if out.resolve()==(src/'app').resolve():
 raise ValueError('A separate candidate directory is required')
if (src/'app/YA14.bin').read_bytes()!=(out/'YA14.bin').read_bytes():
 raise ValueError('Mesh mismatch')
fit=np.load(src/'fit.npz');v=fit['after'];tri=fit['faces']
a=json.loads((src/'app/Characters/candidate.ya14').read_text())
cfg=json.loads((src/'app/views.json').read_text())['views']['07_02']
cx,cy,scale,yaw=cfg['camera']
assert yaw==0
marks=cfg['marks']
mask=np.fromfile(out/'regions.bin','u1',offset=32)
tongue=np.fromfile(out/'tongue.bin','u1',offset=32)
def point(m,v):return np.asarray(m[3:6])@v[m[:3]]
def residual(m,v):return (np.asarray(m[6:8])-[cx,cy])*[90/scale,-90/scale]-point(m,v)[:2]
def kernel(d):
 r=np.minimum(1,d)
 return (1-r)**4*(1+4*r)
delta=np.zeros_like(v)
b,e,n,l=map(float,sys.argv[3:] or [.58,.55,.78,.83])
for title,indices,width,strength in [('brow',range(1,7),41,b),('lid',range(11,23),29,e),('nose',range(7,11),24,n),('mouth',range(23,31),26,l)]:
 rows=[marks[i] for i in indices]
 targets=np.stack([residual(m,v) for m in rows])
 centers=np.array([point(m,v) for m in rows])
 # The lip peaks have an ambiguous color boundary, clamp their lateral travel.
 if title=='mouth':
    targets[1:4,0]=np.clip(targets[1:4,0],-1.7,1.7)
    targets[-1,1]=min(2,targets[-1,1])
 basis=kernel(cdist(v,centers)/width)
 system=np.array([point(m,basis) for m in rows])
 coeff=np.linalg.solve(system+.18*np.eye(len(rows)),targets)
 delta[:,:2]+=strength*basis@coeff
delta[((mask&102)!=0)|(tongue!=0)]=0
x,y,z=v.T
# Shift the alar rim towards the columella and lower the lateral alar lobule.
g=np.exp(-((abs(x)-17)/8)**2-((y+57)/7)**2-((z-31)/10)**2)
delta[:,0]-=n*np.sign(x)*g*1.25
delta[:,1]-=n*g*1.9
delta[:,2]+=n*g*1.15
# Define the central vermilion and carry its edge into the surrounding cheek.
def bump(X,Y,Z,sx,sy,sz):
 return np.exp(-((abs(x)-X)/sx)**2-((y-Y)/sy)**2-((z-Z)/sz)**2)
delta[:,2]+=l*(1.6*bump(7,-86,37,8,5,10)+1.8*bump(4,-103,34,14,5,8)-1.3*bump(0,-94,34,5,3.8,6))
delta[:,1]+=l*(1.35*bump(26,-101,23,9,8,9)-.86*bump(1,-93,34,5,5,8))
delta[((mask&102)!=0)|(tongue!=0)]=0
# Reduce identity gradients in the thin oral commissure fold.
def ramp(q):
 u=np.clip(q,0,1);return u*u*(3-2*u)
delta*=1-(ramp((abs(x)-15)/10)*ramp((32-abs(y+101))/14)*ramp((z-3)/10)*ramp((33-z)/11))[:,None]
# Central profile corrections in pupil-span coordinates.
delta[:,2]-=n*(2.45*bump(0,-59,37,7,5,10)+.8*bump(0,-53,40,9,5,9))
delta[:,2]+=l*(.92*bump(0,-75,36,8,5,9)-.85*bump(0,-90,36,7,5,8)-1.38*bump(0,-110,29,10,5,8))
delta[((mask&102)!=0)|(tongue!=0)]=0
delta[np.linalg.norm(delta,axis=1)<.001]=0
result=v+delta
for start,end in [(1,7),(7,11),(11,23),(23,31)]:
 print(start,end,*[np.linalg.norm([residual(m,w) for m in marks[start:end]],axis=1).mean() for w in (v,result)])
def normal(v):
 p,q,r=v[tri].transpose(1,0,2)
 return np.cross(q-p,r-p)
u,w=normal(v),normal(result)
area=np.linalg.norm(w,axis=1)/np.linalg.norm(u,axis=1)
print('peak shift',np.linalg.norm(delta,axis=1).max(),'area',area.min(),area.max(),'flips',sum((u*w).sum(1)<0))
assert np.isfinite(result).all() and np.all((u*w).sum(1)>0)
for i,row in enumerate(a['Offsets']):
 assert row[0]==i
 row[1:]=(np.asarray(row[1:])+delta[i]).tolist()
np.savez(out/'fit.npz',before=fit['before'],after=result,source=v,faces=tri)
(out/'Characters/candidate.ya14').write_text(json.dumps(a))
