from pathlib import Path
import bpy,sys,numpy as np
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])

a=np.load(out/'patch.npz')
q,mm,after=a['q'],a['mm'],a['fit']
def audit(p,Q):
    mesh=bpy.data.meshes.new('check')
    mesh.from_pydata(p.tolist(),[],Q.tolist())
    mesh.update()
    mesh.calc_loop_triangles()
    T=np.array([t.vertices[:] for t in mesh.loop_triangles])
    tree=BVHTree.FromPolygons(p.tolist(),T.tolist(),all_triangles=True)
    pairs={(tuple(sorted(T[i])),tuple(sorted(T[j]))) for i,j in tree.overlap(tree) if i<j and not set(T[i]).intersection(T[j])}
    bpy.data.meshes.remove(mesh)
    return pairs

old=audit(a['base'],a['baseq'])
new=audit(after,q)
ids=a['ids']
def key(pair):return tuple(sorted(tuple(sorted(t)) for t in pair))
diff={key(ids[list(t)] for t in pair) for pair in new}-{key(pair) for pair in old}
print('bvh',len(old),len(new),len(diff))
from collections import Counter
print(Counter(tuple(min((x-len(a['base']))%360//40 if x>=len(a['base']) else -1 for x in t) for t in pair) for pair in diff))
for pair in sorted(diff):
    print([[int((x-len(a['base']))%360) if x>=len(a['base']) else int(x)+1000 for x in t] for t in pair])
for pair in list(diff)[:0]:print([list(after[np.searchsorted(ids,t)].mean(0).round(2).tolist()) for t in pair])
p=after[q[-int(a['count']):]]
u=np.roll(p,1,1)-p;w=np.roll(p,-1,1)-p
angle=np.degrees(np.arccos(np.clip(np.sum(u*w,2)/(np.linalg.norm(u,axis=2)*np.linalg.norm(w,axis=2)),-1,1)))
N=np.cross(u,w)
bad=np.where((N*N.mean(1,keepdims=True)).sum(2).min(1)<=0)[0]
print('folds',len(bad),bad[:30], 'angles',np.percentile(angle,[0,5,95,100]))
