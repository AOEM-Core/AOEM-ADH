"""Independent Blender BVH collision checks. Counts are triangle pairs."""
from pathlib import Path
import sys,numpy as np
from mathutils.bvhtree import BVHTree
root,mapping,source,*paths=map(Path,sys.argv[sys.argv.index('--')+1:])
model=np.load(source)
g=dict(zip(model['vertex_group_names'],model['vertex_groups'][:,np.load(mapping)]>.5))
m=np.fromfile(root/'regions.bin','u1',offset=32)
f=np.load(root/'fit.npz')['faces']
shell=g['eye_sockets'][f].any(1)&~g['eyes'][f].any(1)&~((m[f]&1)>0).all(1)
inner=f[shell]
eye=f[g['eye_exteriors'][f].all(1)]
rest=f[~shell&~g['eyes'][f].any(1)]
assert len(inner)==972 and len(eye)==1536
def inspect(v):
    def tree(t):return BVHTree.FromPolygons(v.tolist(),t.tolist(),all_triangles=True)
    a=tree(inner)
    ext=a.overlap(tree(eye))
    crossed=[(i,j) for i,j in a.overlap(tree(rest)) if set(inner[i]).isdisjoint(rest[j])]
    selfhit=[(i,j) for i,j in a.overlap(a) if i<j and set(inner[i]).isdisjoint(inner[j])]
    return [len(ext),len(crossed),len(selfhit)]
for path in paths:
    v=np.fromfile(path,'<f4').reshape(-1,len(m),3)
    if path.name=='contacts.raw':v=v[1::2]
    assert np.isfinite(v).all()
    h=np.array([inspect(t) for t in v])
    print(path.name,len(v),'total',h.sum(0),'max',h.max(0),'affected',np.sum(h>0,0))
    print('first hits',[(int(k),h[k].tolist()) for k in np.flatnonzero(h.sum(1))[:6]])
