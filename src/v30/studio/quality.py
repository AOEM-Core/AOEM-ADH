"""Compare guarded geometry across corresponding poses and transition samples."""
import sys,numpy as np
from pathlib import Path
src,dst=map(Path,sys.argv[1:])
mask=np.fromfile(dst/'regions.bin','u1',offset=32)
lingual=np.fromfile(dst/'tongue.bin','u1',offset=32)>0
raw=(dst/'YA14.bin').read_bytes()
n,m=map(int,np.frombuffer(raw,'<i4',2))
faces=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)[:,[0,1,2,0,2,3]].reshape(-1,3)
def sequence(root):
 return np.concatenate([np.fromfile(root/'contacts.raw','f').reshape(26,2,n,3)[:,1],np.fromfile(root/'sweep.raw','f').reshape(-1,n,3)])
A,B=sequence(src),sequence(dst)
assert np.array_equal(A[:,mask&96>0],B[:,mask&96>0])
assert np.array_equal(A[0,~lingual],B[0,~lingual])
for tag,ids in [('tongue',lingual),('skin',mask&1>0)]:
 F=faces[ids[faces].all(1)]
 def normals(v):
  a,b,c=v[F].transpose(1,0,2);return np.cross(b-a,c-a)
 if tag in ('tongue','skin'):
  for label,seq in [('reference',A),('candidate',B)]:
   ref=normals(seq[0]);minarea=1.e8;reverse=0
   for frame in seq:
    tri=normals(frame);minarea=min(minarea,.5*np.linalg.norm(tri,axis=1).min())
    reverse+=np.count_nonzero((ref*tri).sum(1)<0)
   print(tag,'orientation vs own neutral',label,reverse,'min area',minarea)
  print(tag,'faces differing by over 90 degrees from old pose',np.flatnonzero(np.any([(normals(x)*normals(y)).sum(1)<0 for x,y in zip(A,B)],axis=0)))
 moves=np.linalg.norm((B-A)[:,ids],axis=2)
 print(tag,'move mean p99 peak',moves.mean(),np.percentile(moves,99),moves.max())
 flips=0;ratios=[]
 for a,b in zip(A,B):
  p,q=normals(a),normals(b)
  flips+=np.count_nonzero((p*q).sum(1)<=0)
  ratios.append(np.linalg.norm(q,axis=1)/np.maximum(np.linalg.norm(p,axis=1),1e-9))
 print('normal sign changes',flips,'area ratios min p1 p99 max',np.percentile(ratios,[0,1,99,100]))
 for name,data in [('before',A),('after',B),('correction',B-A)]:
  seq=data[26:,ids].reshape(24,11,-1,3)
  print(name,'peak step and peak second difference',*[np.linalg.norm(np.diff(seq,n=k,axis=1),axis=3).max() for k in [1,2]])
