from pathlib import Path
import bpy,sys,numpy as np
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
a=np.load(out/'shapeC.npz')
f,q,mm=a['f'],a['q'],a['mm']
def pairs(x):
    tree=BVHTree.FromPolygons(x.tolist(),f.tolist(),all_triangles=True)
    return {(i,j) for i,j in tree.overlap(tree) if i<j and not set(f[i]).intersection(f[j])}
def norm(x):
    i,j,k=x[f].transpose(1,0,2)
    return np.cross(j-i,k-i)
v,t=a['before'],a['after']
print('new overlaps',len(pairs(t)-pairs(v)),'turned normals',((norm(v)*norm(t)).sum(1)<=0).sum())
