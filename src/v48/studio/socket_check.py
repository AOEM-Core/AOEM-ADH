"""Blender audit for the eye socket excluded by the exterior skin mask."""
from pathlib import Path
from mathutils.bvhtree import BVHTree
import sys,numpy as np
mapping,source,*roots=map(Path,sys.argv[sys.argv.index('--')+1:])
model=np.load(source)
g=dict(zip(model['vertex_group_names'],model['vertex_groups'][:,np.load(mapping)]>.5))
for root in roots:
    m=np.fromfile(root/'regions.bin','u1',offset=32)
    f=np.load(root/'fit.npz')['faces']
    ext=f[g['eye_exteriors'][f].all(1)]
    inner=f[g['eye_sockets'][f].any(1)&~g['eyes'][f].any(1)&~((m[f]&1)>0).all(1)]
    def count(v):
        def tree(t):return BVHTree.FromPolygons(v.tolist(),t.tolist(),all_triangles=True)
        return len(tree(ext).overlap(tree(inner)))
    seq=np.fromfile(root/'contacts.raw','<f4').reshape(26,2,len(m),3)[:,1]
    print(root,len(ext),len(inner),[count(seq[i]) for i in (0,1,11,24)])
