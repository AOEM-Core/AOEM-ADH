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
with (out/'audit.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['phase','new_pairs','normal_dot_nonpositive','min_area_projected','max_edge_ratio','edge_a','edge_b','old_mm','new_mm'])
    for k,(v,t) in enumerate(zip(before,after)):
        new=pairs(t)-pairs(v)
        original=norm(v)
        ratio=(original*norm(t)).sum(1)/(original**2).sum(1)
        stretch=length(t)/np.maximum(length(v),1e-9)
        i=stretch.argmax()
        writer.writerow([k,len(new),(ratio<=0).sum(),ratio.min(),stretch[i],*edges[i],length(v)[i]*mm,length(t)[i]*mm])
with (out/'swept.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['phase','side','signed_volume_mm3','outward_mm3','inward_mm3','max_shift_mm'])
    for k,(v,t) in enumerate(zip(before,after)):
        np.testing.assert_array_equal(v[:,:2],t[:,:2])
        dz=(t-v)[:,2]-a['offset']
        flux=norm(v)[:,2]*dz[f].mean(1)*mm**3/2
        for side in (-1,1):
            sel=side*v[:,0]>0
            val=flux[sel[f].all(1)]
            writer.writerow([k,side,val.sum(),val[val>0].sum(),val[val<0].sum(),abs(dz[sel]).max()*mm])
print('done')
