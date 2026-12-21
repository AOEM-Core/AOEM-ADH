from pathlib import Path
import bpy,sys,numpy as np
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
a=np.load(out/'study.npz')
f,q,mm=a['f'],a['q'],a['mm']
def pairs(x):
    tree=BVHTree.FromPolygons(x.tolist(),f.tolist(),all_triangles=True)
    return {(i,j) for i,j in tree.overlap(tree) if i<j and not set(f[i]).intersection(f[j])}
def norm(x):
    i,j,k=x[f].transpose(1,0,2)
    return np.cross(j-i,k-i)
import csv
before,after=a['before'],a['after']
edges=np.column_stack((q.ravel(),np.roll(q,1,axis=1).ravel()))
def length(p):return np.linalg.norm(p[edges[:,0]]-p[edges[:,1]],axis=1)
for k in [85,95,100]:
    hits=pairs(after[k])-pairs(before[k])
    for i,j in sorted(hits)[:4]: print(k,f[i],f[j],after[k,f[i]].mean(0).round(1),after[k,f[j]].mean(0).round(1))
