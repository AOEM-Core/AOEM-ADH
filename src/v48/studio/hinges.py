"""Hinge angles on the same upper lid patch across a guarded blink."""
import sys
from pathlib import Path
import numpy as np

def run(paths):
    root=paths[0]
    m=np.fromfile(root/'regions.bin','u1',offset=32)
    f=np.load(root/'fit.npz')['faces']
    f=f[((m[f]&1)>0).all(1)]
    def read(p):return np.fromfile(p/'sweep.raw','<f4').reshape(24,11,len(m),3)[0].astype(float)
    neutral=read(root)[0]
    pairs={}
    for i,face in enumerate(f):
        for a,b in zip(face,np.roll(face,1)):
            pairs.setdefault(tuple(sorted([a,b])),[]).append(i)
    def normals(v):
        a,b,c=v[f].transpose(1,0,2)
        n=np.cross(b-a,c-a)
        return n/np.maximum(np.linalg.norm(n,axis=1,keepdims=True),1e-12)
    n=normals(neutral)
    fixed=[]
    for (a,b),idx in pairs.items():
        x,y,z=(neutral[a]+neutral[b])*.5
        if len(idx)==2 and 24<abs(x)<72 and -6<y<18 and z>-19 and n[idx,2].mean()>.1:
            fixed.append([*idx,abs(x)])
    i,j,x=np.array(fixed).T
    i,j=i.astype(int),j.astype(int)
    print('hinges',len(x),'medial',sum(x<39))
    for path in paths:
        angles=[]
        for v in read(path):
            n=normals(v)
            angles.append(np.degrees(np.arccos(np.clip(np.sum(n[i]*n[j],axis=1),-1,1))))
        a=np.array(angles)
        for name,sub in [('medial',x<39),('lateral',x>=57),('all',x>0)]:
            p=a[:,sub]
            print(path.name,name,'P95',np.percentile(p,95,axis=1).round(2),'closed max',round(p[-1].max(),2),'peak angular step',round(abs(np.diff(p,axis=0)).max(),2))
if __name__=='__main__':run(list(map(Path,sys.argv[1:])))
