from pathlib import Path
import bpy,sys,numpy as np
out=Path(sys.argv[-1])
a=np.load(out/'study.npz')
mm=a['mm']
def coords(x):return x[:,[0,2,1]]*[mm,-mm,mm]
bpy.ops.wm.read_factory_settings(use_empty=True)
scene=bpy.context.scene
scene.unit_settings.system='METRIC'
scene.unit_settings.scale_length=.001
scene.frame_end=101
mesh=bpy.data.meshes.new('Head')
mesh.from_pydata(coords(a['after'][0]).tolist(),[],a['q'].tolist());mesh.update()
obj=bpy.data.objects.new('55 surface study only',mesh)
scene.collection.objects.link(obj)
bpy.context.view_layer.objects.active=obj
obj.select_set(True)
obj.shape_key_add(name='Open')
for i,x in enumerate(a['after'][1:],1):
    key=obj.shape_key_add(name='Closure %d'%i)
    key.data.foreach_set('co',coords(x).astype('f').ravel())
    for frame in [i,i+1,i+2]:
        key.value=float(frame==i+1)
        key.keyframe_insert(data_path='value',frame=frame)
scene.frame_set(101)
dest=out/'Profile-55.blend'
assert not dest.exists()
bpy.ops.wm.save_as_mainfile(filepath=str(dest.resolve()))
bpy.ops.wm.open_mainfile(filepath=str(dest.resolve()))
obj=bpy.context.scene.objects['55 surface study only']
for i,x in enumerate(a['after']):
    bpy.context.scene.frame_set(i+1)
    mesh=obj.evaluated_get(bpy.context.evaluated_depsgraph_get()).data
    p=np.empty_like(x,dtype='f')
    mesh.vertices.foreach_get('co',p.ravel())
    np.testing.assert_allclose(p,coords(x),atol=.00006,rtol=0)
print('verified all 101 samples')
