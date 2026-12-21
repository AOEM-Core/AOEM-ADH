"""Create a material-free inspection copy with exact contact samples. Run in factory Blender with -- APP OUTPUT.blend."""
import sys,bpy,numpy as np
from pathlib import Path
root,out=map(Path,sys.argv[sys.argv.index('--')+1:])
if out.exists():raise FileExistsError(out)
raw=(root/'YA14.bin').read_bytes()
n,m=map(int,np.frombuffer(raw,'<i4',2))
q=np.frombuffer(raw,'<i4',m*4,16).reshape(-1,4)
v=np.fromfile(root/'dense.raw','<f4').reshape(3,101,n,3)[0,::25]
v=(v[:,:,[0,2,1]]*[1,-1,1]/90).astype('f')
bpy.ops.wm.read_factory_settings(use_empty=True)
mesh=bpy.data.meshes.new('Contact inspection')
mesh.from_pydata(v[0].tolist(),[],q.tolist());mesh.update()
assert not mesh.validate()
obj=bpy.data.objects.new('ASR Studio | 14.46 | Contact samples',mesh)
bpy.context.collection.objects.link(obj)
bpy.context.view_layer.objects.active=obj
obj.select_set(True)
import hashlib
masks=[]
for filename in ['regions.bin','tongue.bin']:
 blob=(root/filename).read_bytes()
 assert blob[:32]==hashlib.sha256(raw).digest() and len(blob)==32+n
 masks.append(np.frombuffer(blob,'u1',offset=32))
for name,flags in [('Tongue',masks[1]),('Teeth',masks[0]&32),('Gums',masks[0]&64),('Outer skin',masks[0]&1)]:
 obj.vertex_groups.new(name=name).add(np.flatnonzero(flags).tolist(),1.0,'REPLACE')
mesh.polygons.foreach_set('use_smooth',np.ones(m,dtype=bool))
obj.shape_key_add(name='Neutral')
for k in range(1,len(v)):
 key=obj.shape_key_add(name=f'Blink {25*k}%',from_mix=False)
 key.data.foreach_set('co',v[k].ravel())
for area in bpy.context.screen.areas:
 if area.type=='VIEW_3D':
  s=area.spaces.active;s.shading.type='SOLID';s.shading.color_type='SINGLE';s.shading.single_color=(1,1,1)
  s.overlay.show_overlays=False;s.region_3d.view_distance=7
  from mathutils import Quaternion
  s.region_3d.view_rotation=Quaternion((.70710678,.70710678,0,0));s.region_3d.view_perspective='ORTHO'
# Step through exact samples without interpolating mesh coordinates.
for i,key in enumerate(obj.data.shape_keys.key_blocks):
 if not i:continue
 for frame in range(1,6):
  key.value=float(i==frame-1)
  key.keyframe_insert('value',frame=frame)
bpy.context.scene.frame_end=5
bpy.context.scene.frame_set(1)
bpy.ops.wm.save_as_mainfile(filepath=str(out),compress=True)
bpy.ops.wm.open_mainfile(filepath=str(out))
mesh=bpy.context.scene.objects[0].data
assert len(mesh.vertices)==n and len(mesh.polygons)==m and not mesh.materials and not mesh.uv_layers
arr=np.empty(n*3,'f')
assert len(mesh.shape_keys.key_blocks)==5
for i,key in enumerate(mesh.shape_keys.key_blocks):
 key.data.foreach_get('co',arr)
 assert np.array_equal(arr,v[i].ravel())
print('5 blink stages read back exactly',n,m)
