"""Probe face interiors as well as endpoints on unchanged topology."""
import sys,csv,numpy as np
from pathlib import Path
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
data=np.load(out/'study.npz')
ids=np.load(out/'indices.npz')
x=data['after']
f=data['f']
lining=f[np.isin(f,ids['liner']).all(1)]
sphere=BVHTree.FromPolygons(x[0].tolist(),ids['eye'].tolist(),all_triangles=True)
with (out/'surface.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['phase','eye_intersections','sample_min_mm','face','bary_index'])
    w=np.array([(i,j,4-i-j) for i in range(5) for j in range(5-i)])/4
    for k,v in enumerate(x):
        mesh=BVHTree.FromPolygons(v.tolist(),lining.tolist(),all_triangles=True)
        points=(w@v[lining]).reshape(-1,3)
        distances=np.array([sphere.find_nearest(vv)[3] for vv in points])
        i=distances.argmin()
        writer.writerow([k,len(mesh.overlap(sphere)),distances[i]*data['mm'],i//len(w),i%len(w)])
print('triangle count',len(lining))
