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
p=after[q[-int(a['count']):]]
u=np.roll(p,1,1)-p;w=np.roll(p,-1,1)-p
angle=np.degrees(np.arccos(np.clip(np.sum(u*w,2)/(np.linalg.norm(u,axis=2)*np.linalg.norm(w,axis=2)),-1,1)))
N=np.cross(u,w)
bad=np.where((N*N.mean(1,keepdims=True)).sum(2).min(1)<=0)[0]
print('folds',len(bad),bad[:30], 'angles',np.percentile(angle,[0,5,95,100]))

assert not diff and not len(bad)
print("mesh",after.shape,q.shape)
assert np.array_equal(after[ids<len(a['base'])],a['base'][ids[ids<len(a['base'])]])
if '--verify' in sys.argv:sys.exit(0)
target=out/'Profile-69.blend'
assert not target.exists()
bpy.ops.wm.read_factory_settings(use_empty=True)
scene=bpy.context.scene
scene.unit_settings.system='METRIC'
scene.unit_settings.scale_length=.001
mesh=bpy.data.meshes.new('Neutral')
points=after[:,[0,2,1]]*[mm,-mm,mm]
mesh.from_pydata(points.tolist(),[],q.tolist())
mesh.update()
obj_wire=True
mesh.polygons.foreach_set('use_smooth',np.ones(len(mesh.polygons),dtype=bool))
obj=bpy.data.objects.new('V14.69 static profile study',mesh)
scene.collection.objects.link(obj)
obj.show_wire=True
obj.show_all_edges=True
bpy.context.view_layer.objects.active=obj
obj.select_set(True)
from mathutils import Quaternion
for area in bpy.context.screen.areas:
    if area.type=='VIEW_3D':
        view=area.spaces.active
        view.overlay.show_overlays=True
        view.shading.type='SOLID'
        view.shading.color_type='SINGLE'
        view.shading.single_color=(.83,.83,.83)
        region=view.region_3d
        region.view_rotation=Quaternion((1,0,0),np.pi/2)
        region.view_location=(0,63,0)
        region.view_distance=225
        region.view_perspective='ORTHO'
bpy.ops.wm.save_as_mainfile(filepath=str(target.resolve()))
bpy.ops.wm.open_mainfile(filepath=str(target.resolve()))
arr=np.empty(points.shape,dtype=np.float32)
bpy.context.scene.objects[0].data.vertices.foreach_get('co',arr.ravel())
np.testing.assert_allclose(arr,points,atol=.00005)
print('static mesh verified')
