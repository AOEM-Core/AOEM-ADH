from pathlib import Path
import bpy,sys,numpy as np
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
data=np.load(out/'shell.npz')
q,mm=data['q'],data['mm']
def coords(x):return x[:,[0,2,1]]*[mm,-mm,mm]
bpy.ops.wm.read_factory_settings(use_empty=True)
scene=bpy.context.scene
scene.unit_settings.system='METRIC'
scene.unit_settings.scale_length=.001
scene.frame_end=5
def add(name,x,f,color):
    mesh=bpy.data.meshes.new(name)
    mesh.from_pydata(coords(x).tolist(),[],f.tolist());mesh.update()
    obj=bpy.data.objects.new(name,mesh)
    scene.collection.objects.link(obj)
    obj.color=(*color,1)
    return obj
eye=data['eye']
f=data['faces']
f=f[(eye[f,0]>0).all(1)]
idx,ids=np.unique(f,return_inverse=True)
add('Globe',eye[idx],ids.reshape(-1,3),(.21,.45,.91))
ball=BVHTree.FromPolygons(eye.tolist(),f.tolist(),all_triangles=True)
for area in bpy.context.screen.areas:
    if area.type=='VIEW_3D':area.spaces.active.shading.color_type='OBJECT'
for j,name in enumerate(['Upper','Lower']):
    seq=data['states'][:,j]
    faces=q[:,::-1] if j==0 else q
    obj=add(name,seq[0],faces,[(.08,.75,.55),(1,.38,.09)][j])
    obj.shape_key_add(name='Open')
    for i,x in enumerate(seq):
        mesh=BVHTree.FromPolygons(x.tolist(),faces.tolist())
        print(name,i,'globe overlaps',len(mesh.overlap(ball)))
        if i==0:continue
        k=obj.shape_key_add(name=str(i*25))
        k.data.foreach_set('co',coords(x).astype('f').ravel())
        for h in range(5):
            k.value=float(i==h)
            k.keyframe_insert(data_path='value',frame=h+1)
scene.frame_set(5)
dest=out/'Shell-52.blend'
assert not dest.exists()
bpy.ops.wm.save_as_mainfile(filepath=str(dest.resolve()))
bpy.ops.wm.open_mainfile(filepath=str(dest.resolve()))
for i,pair in enumerate(data['states']):
    bpy.context.scene.frame_set(i+1)
    for name,x in zip(['Upper','Lower'],pair):
        mesh=bpy.data.objects[name].evaluated_get(bpy.context.evaluated_depsgraph_get()).data
        p=np.empty_like(x,dtype='f')
        mesh.vertices.foreach_get('co',p.ravel())
        np.testing.assert_allclose(p,coords(x),atol=.00006,rtol=0)
print('verified five states')
