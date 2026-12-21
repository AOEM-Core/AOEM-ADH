"""Factory Blender audit and isolated sample copy, no native asset writes."""
from pathlib import Path
import bpy,sys,csv,numpy as np
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
a=np.load(out/'evaluated.npz')
seq,f,q,w,mm=[a[k] for k in ('v','f','q','weight','mm')]
def moved(x,step):
    return x+[0,0,1]*w[:,None]*step/mm
def pairs(x):
    tree=BVHTree.FromPolygons(x.tolist(),f.tolist(),all_triangles=True)
    return {(i,j) for i,j in tree.overlap(tree) if i<j and not set(f[i]).intersection(f[j])}
with (out/'intersection.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['blink','offset_mm','baseline','current','new'])
    for i in range(0,101,5):
        baseline=pairs(seq[i])
        for step in [.5,1,1.5,2]:
            now=pairs(moved(seq[i],step))
            writer.writerow([i,step,len(baseline),len(now),len(now-baseline)])
bpy.ops.wm.read_factory_settings(use_empty=True)
scene=bpy.context.scene
scene.unit_settings.system='METRIC'
scene.unit_settings.scale_length=.001
scene.frame_start=1;scene.frame_end=5
def coords(x):return x[:,[0,2,1]]*[mm,-mm,mm]
mesh=bpy.data.meshes.new('Study')
mesh.from_pydata(coords(seq[0]).tolist(),[],q.tolist());mesh.update()
obj=bpy.data.objects.new('V14.51 | Study only',mesh)
scene.collection.objects.link(obj)
bpy.context.view_layer.objects.active=obj
obj.select_set(True)
obj.shape_key_add(name='V46 neutral')
shape=obj.shape_key_add(name='Orbit shift (model mm)')
shape.slider_max=2
shape.data.foreach_set('co',coords(moved(seq[0],1)).astype('f').ravel())
for i in range(1,5):
    k=obj.shape_key_add(name='Blink %d%%'%(25*i))
    k.data.foreach_set('co',coords(seq[i*25]).astype('f').ravel())
    for j in range(5):
        k.value=float(i==j)
        k.keyframe_insert(data_path='value',frame=j+1)
for i in range(5):
    k=obj.shape_key_add(name='Native 2mm %d%%'%(25*i))
    k.data.foreach_set('co',coords(a['native'][0,25*i].astype(float)).astype('f').ravel())
    k.value=0
scene.frame_set(1)
dest=out/'Orbit-51.blend'
assert not dest.exists()
bpy.ops.wm.save_as_mainfile(filepath=str(dest.resolve()))
bpy.ops.wm.open_mainfile(filepath=str(dest.resolve()))
obj=bpy.context.scene.objects['V14.51 | Study only']
for step in [0,.5,1,1.5,2]:
    obj.data.shape_keys.key_blocks[1].value=step
    for i in range(5):
        bpy.context.scene.frame_set(i+1)
        data=obj.evaluated_get(bpy.context.evaluated_depsgraph_get()).data
        p=np.empty((len(w),3),'f');data.vertices.foreach_get('co',p.ravel())
        np.testing.assert_allclose(p,coords(moved(seq[i*25],step)),atol=.00006,rtol=0)
print('25 evaluated samples verified')

bpy.context.scene.frame_set(1)
obj.data.shape_keys.key_blocks[1].value=0.
for i in range(5):
    obj.data.shape_keys.key_blocks[6+i].value=1.
    data=obj.evaluated_get(bpy.context.evaluated_depsgraph_get()).data
    p=np.empty((len(w),3),'f');data.vertices.foreach_get('co',p.ravel())
    np.testing.assert_allclose(p,coords(a['native'][0,25*i].astype(float)),atol=.00006,rtol=0)
    obj.data.shape_keys.key_blocks[6+i].value=0.
print('5 native shapes verified')
