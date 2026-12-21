"""Measure collisions touching the modified region in all native exports."""
from pathlib import Path
from mathutils.bvhtree import BVHTree
import numpy as np,sys,csv
old,work=map(Path,sys.argv[-2:])
a=np.load(work/'sweep.npz')
w=a['weight'];f=a['f']
changed=f[(w[f]>0).any(1)]
fixed=f[(w[f]==0).all(1)]
def hits(v):
    p=v.tolist()
    def tree(t):return BVHTree.FromPolygons(p,t.tolist(),all_triangles=True)
    x=tree(changed);y=tree(fixed)
    return sum(1 for i,j in x.overlap(x) if i<j and not set(changed[i]).intersection(changed[j]))+sum(1 for i,j in x.overlap(y) if not set(changed[i]).intersection(fixed[j]))
with (work/'native_checks.csv').open('w',newline='') as fp:
    writer=csv.writer(fp);writer.writerow('file frame affected_intersections min_area_ratio min_normal_cos'.split())
    for name in ['dense.raw','contacts.raw','sweep.raw']:
        def read(folder):
            t=np.fromfile(folder/name,'<f4').reshape(-1,len(w),3)
            return t[1::2] if name=='contacts.raw' else t
        def normals(v):
            a,b,c=v[changed].astype(float).transpose(1,0,2)
            return np.cross(b-a,c-a)
        x,y=read(old),read(work/'app')
        assert x.shape==y.shape and np.isfinite(y).all()
        for i,(before,after) in enumerate(zip(x,y)):
            u,z=normals(before),normals(after)
            l,r=np.linalg.norm(u,axis=1),np.linalg.norm(z,axis=1)
            writer.writerow([name,i,hits(after),(r/l).min(),((u*z).sum(1)/l/r).min()])
        print(name,len(y))
