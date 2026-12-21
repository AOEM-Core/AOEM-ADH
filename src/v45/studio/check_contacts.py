"""Blender background verification. Pass reference and candidate app paths after --."""
import numpy as np,sys
from mathutils.bvhtree import BVHTree
from pathlib import Path
src,root=map(Path,sys.argv[sys.argv.index('--')+1:][:2])
mask=np.fromfile(root/'regions.bin','u1')[32:]
raw=(root/'YA14.bin').read_bytes()
n,m=map(int,np.frombuffer(raw,'<i4',2))
assert n==len(mask)
faces=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)[:,[0,1,2,0,2,3]].reshape(-1,3)
# Include contiguous nasal lining in the independent collision audit.
neutral=np.load(root/'fit.npz')['source']
x,y,z=neutral.T
lining=(mask==0)&(abs(x)<37)&(y>-78)&(y<-36)&(z>10)
mask=mask.copy()
mask[lining]=1
print('additional nasal vertices',int(lining.sum()))
f=faces[(mask[faces]&1).all(1)]
def pairs(v):
 t=BVHTree.FromPolygons(v.tolist(),f.tolist(),all_triangles=True)
 return [(i,j) for i,j in t.overlap(t) if i<j and set(f[i]).isdisjoint(f[j])]
def read(p):
 return np.fromfile(p/'contacts.raw','<f4').reshape(26,2,n,3)
a,b=read(src),read(root)
fit=np.load(root/'fit.npz')
shift=fit['after']-fit['source']
change=(b[:,0]-a[:,0])-shift
identity_error=np.max(abs(change[:,(mask&6)==0]))
print("globe motion delta",abs(change[:,(mask&6)>0]).max())
assert abs(change[0]).max()<.0001
print('expression delta residual',identity_error)
assert identity_error<.0001 and np.isfinite(b).all()
print('neutral',np.max(abs(a[0]-b[0])))
def normals(v):
 p,q,r=v[f].transpose(1,0,2)
 return np.cross(q-p,r-p)
for name,seq in [('before',a[:,1]),('after',b[:,1])]:
 hits=[len(pairs(v)) for v in seq]
 print(name,sum(hits[:24]),hits[24:],[(i,h) for i,h in enumerate(hits[:24]) if h])
D=np.linalg.norm(a[:,1]-b[:,1],axis=2)
print('peak movement',D.max(),'total shifted',np.count_nonzero(D))
print('reversed normals',sum(np.sum((normals(v)*normals(w)).sum(1)<=0) for v,w in zip(a[:,1],b[:,1])))
tongueData=(root/'tongue.bin').read_bytes()
import hashlib
assert hashlib.sha256(raw).digest()==tongueData[:32]
lingual=np.frombuffer(tongueData,'u1',offset=32)>0
def tree(v,bit):
 return BVHTree.FromPolygons(v.tolist(),faces[(lingual[faces] if bit==256 else (mask[faces]&bit)>0).all(1)].tolist(),all_triangles=True)
ff=faces[lingual[faces].all(1)]
def inside(v):
 skin,eyes,dent,gums,tongue=[tree(v,i) for i in (1,6,32,64,256)]
 return np.array([len(x.overlap(y)) for x,y in [(skin,eyes),(skin,dent),(skin,gums),(skin,tongue),(dent,tongue),(gums,tongue)]]+[sum(1 for x,y in tongue.overlap(tongue) if x<y and set(ff[x]).isdisjoint(ff[y]))])
for seq in [a[:,1],b[:,1]]:
 hits=np.array([inside(v) for v in seq])
 print('internal skin/eye skin/teeth skin/gums skin/tongue teeth/tongue gums/tongue tongue/self',hits[0],hits[:24].sum(0),hits[24:].sum(0))
print('neutral skin peak',np.max(abs(a[0,1,mask&1>0]-b[0,1,mask&1>0])))
print('dental peak',np.max(abs(a[:,1,mask&96>0]-b[:,1,mask&96>0])))
if (root/'sweep.raw').exists() and '--quick' not in sys.argv:
 counts=np.array([inside(v) for v in np.fromfile(root/'sweep.raw','<f4').reshape(-1,n,3)]).reshape(24,11,-1)
 print('interior transitions',counts[:,1:-1].sum((0,1)))
 print('bad transitions',[(k,h.sum(0).tolist()) for k,h in enumerate(counts) if h.sum()])
 seq=np.fromfile(root/'sweep.raw','<f4').reshape(24,11,n,3)
 assert np.isfinite(seq).all()
 print('endpoint',np.max(abs(seq[:,0]-b[:24,1])),np.max(abs(seq[:,-1]-np.roll(b[:24,1],-1,axis=0))))
 hits=np.array([[len(pairs(v)) for v in row] for row in seq])
 print('sweep',hits.sum(),hits.max(),np.count_nonzero(hits))
 for k in range(24):
    if hits[k].sum():print(k,hits[k])
 print('peak step',np.linalg.norm(np.diff(seq,axis=1),axis=3).max())




if '--dense-blink' in sys.argv:
 seq=np.fromfile(root/'dense.raw','<f4').reshape(3,101,n,3)
 assert np.isfinite(seq).all()
 for k,row in enumerate(seq):
    hits=np.array([len(pairs(v)) for v in row])
    internal=np.array([inside(v) for v in row])
    assert np.array_equal(row[-1],b[[1,11,24][k],1])
    print('dense',k,'self',int(hits.sum()),'steps',np.flatnonzero(hits).tolist(),'internal',internal.sum(0))
    print('peak step',np.linalg.norm(np.diff(row,axis=0),axis=2).max())
