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
for mode in ('after','limited'):
    after=a[mode]
    with (out/(mode+'.csv')).open('w',newline='') as fp:
        writer=csv.writer(fp)
        writer.writerow(['phase','new_pairs','normal_dot_nonpositive','min_area_projected','max_edge_ratio','edge_a','edge_b','old_mm','new_mm'])
        for k,(v,t) in enumerate(zip(before,after)):
            new=pairs(t)-pairs(v)
            original=norm(v)
            ratio=(original*norm(t)).sum(1)/(original**2).sum(1)
            stretch=length(t)/np.maximum(length(v),1e-9)
            i=stretch.argmax()
            writer.writerow([k,len(new),(ratio<=0).sum(),ratio.min(),stretch[i],*edges[i],length(v)[i]*mm,length(t)[i]*mm])
    print('done')
