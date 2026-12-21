"""Actual nearest eye-triangle distances on corresponding changed lid samples."""
from mathutils.bvhtree import BVHTree
import sys,json,numpy as np

def compare(a,b):
    for key in ('q','extra','charts','lower','contact','counts'):
        if not np.array_equal(a[key],b[key]):
            raise ValueError(key)
    n=int(a['counts'][0])
    x,y=a['world_mm'],b['world_mm']
    if not np.array_equal(x[n:],y[n:]):
        raise ValueError('Globe changed')
    tree=BVHTree.FromPolygons(x[n:].tolist(),(a['extra'].astype(int)-n).tolist(),all_triangles=True)
    for name in ('charts','lower','contact'):
        ids=np.unique(a[name])
        ids=ids[np.any(x[ids]!=y[ids],axis=1)]
        if not ids.size:
            print(json.dumps(dict(region=name,count=0,before_min=None,after_min=None,peak_change=0.)))
            continue
        def distances(p):
            return np.array([tree.find_nearest(v)[3] for v in p[ids]])
        old,new=distances(x),distances(y)
        print(json.dumps(dict(region=name,count=len(ids),before_min=float(old.min()),
              after_min=float(new.min()),peak_change=float(abs(new-old).max()))))

if __name__=='__main__':
    first,second=sys.argv[sys.argv.index('--')+1:]
    with np.load(first,allow_pickle=False) as a,np.load(second,allow_pickle=False) as b:
        compare(a,b)

