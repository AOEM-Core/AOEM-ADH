from pathlib import Path
import bpy,sys,numpy as np
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
a=np.load(out/'shape.npz')
f,q,mm=a['f'],a['q'],a['mm']
def pairs(x):
    tree=BVHTree.FromPolygons(x.tolist(),f.tolist(),all_triangles=True)
    return {(i,j) for i,j in tree.overlap(tree) if i<j and not set(f[i]).intersection(f[j])}
def norm(x):
    i,j,k=x[f].transpose(1,0,2)
    return np.cross(j-i,k-i)
v,t=a['before'],a['after']
print('new overlaps',len(pairs(t)-pairs(v)),'turned normals',((norm(v)*norm(t)).sum(1)<=0).sum())
bpy.ops.wm.read_factory_settings(use_empty=True)
scene=bpy.context.scene
scene.unit_settings.system='METRIC'
scene.unit_settings.scale_length=.001
def coords(x):return x[:,[0,2,1]]*[mm,-mm,mm]
mesh=bpy.data.meshes.new('Closed')
mesh.from_pydata(coords(v).tolist(),[],q.tolist());mesh.update()
obj=bpy.data.objects.new('Closed | static study',mesh)
scene.collection.objects.link(obj)
bpy.context.view_layer.objects.active=obj
obj.select_set(True)
obj.shape_key_add(name='51 closed')
k=obj.shape_key_add(name='52 static profile')
k.data.foreach_set('co',coords(t).astype('f').ravel())
k.value=1
dest=out/'Closed-52.blend'
assert not dest.exists()
bpy.ops.wm.save_as_mainfile(filepath=str(dest.resolve()))
bpy.ops.wm.open_mainfile(filepath=str(dest.resolve()))
obj=bpy.context.scene.objects['Closed | static study']
for j,x in enumerate((v,t)):
    obj.data.shape_keys.key_blocks[1].value=j
    data=obj.evaluated_get(bpy.context.evaluated_depsgraph_get()).data
    p=np.empty((len(v),3),'f');data.vertices.foreach_get('co',p.ravel())
    np.testing.assert_allclose(p,coords(x),atol=.00006,rtol=0)
print('verified both shapes')
