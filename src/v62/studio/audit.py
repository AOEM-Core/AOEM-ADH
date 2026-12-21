from pathlib import Path
import bpy,sys,numpy as np
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
a=np.load(out/'neutral.npz')
f,q,mm=a['f'],a['q'],a['mm']
def pairs(x):
    tree=BVHTree.FromPolygons(x.tolist(),f.tolist(),all_triangles=True)
    return {(i,j) for i,j in tree.overlap(tree) if i<j and not set(f[i]).intersection(f[j])}
def norm(x):
    i,j,k=x[f].transpose(1,0,2)
    return np.cross(j-i,k-i)
import csv
before,after=a['original'],a['fit']
edges=np.column_stack((q.ravel(),np.roll(q,1,axis=1).ravel()))
def length(p):return np.linalg.norm(p[edges[:,0]]-p[edges[:,1]],axis=1)

added=pairs(after)-pairs(before)
print('added',len(added),'total',len(pairs(after)))
for i,j in sorted(added)[:2]:print(before[f[[i,j]]].mean(1))
ratio=(norm(before)*norm(after)).sum(1)/(norm(before)**2).sum(1)
print('area',ratio.min(),'edge',(length(after)/length(before)).max())
