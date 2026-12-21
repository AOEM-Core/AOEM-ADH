from pathlib import Path
import bpy,sys,numpy as np,csv
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
a=np.load(out/'study.npz')
ids=np.load(out/'indices.npz')
mm=a['mm']
with (out/'clearance.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['phase','version','zone','min_mm','median_mm','max_mm'])
    for k,(v,t) in enumerate(zip(a['before'],a['after'])):
        ball=BVHTree.FromPolygons(v.tolist(),ids['eye'].tolist(),all_triangles=True)
        for zone in ['back','liner']:
            for version,x in [(55,v),(56,t)]:
                dist=np.array([ball.find_nearest(p)[3]*mm for p in x[ids[zone]]])
                writer.writerow([k,version,zone,dist.min(),np.median(dist),dist.max()])
                if k==100:print(version,zone,np.percentile(dist,[0,50,100]))
