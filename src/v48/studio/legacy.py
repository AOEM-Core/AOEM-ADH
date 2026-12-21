"""Blender factory background, read-only reference extraction."""
from pathlib import Path
import bpy,sys,numpy as np
out=Path(sys.argv[-1])
scene=bpy.context.scene
scene.frame_set(1)
dg=bpy.context.evaluated_depsgraph_get()
data={'scale':scene.unit_settings.scale_length}
print('UNITS',scene.unit_settings.system,data['scale'])
for i,o in enumerate(scene.objects):
 if o.type!='MESH':continue
 ob=o.evaluated_get(dg)
 me=ob.data
 v=np.empty((len(me.vertices),3),'f')
 me.vertices.foreach_get('co',v.ravel())
 if not len(v):continue
 mat=np.array(ob.matrix_world)
 v=v@mat[:3,:3].T+mat[:3,3]
 f=np.empty((len(me.loop_triangles),3),'i')
 me.loop_triangles.foreach_get('vertices',f.ravel())
 print('OBJECT',i,o.name,len(v),v.min(0).round(4),v.max(0).round(4),[g.name for g in o.vertex_groups if 'eye' in g.name.lower()][:8],o.hide_render)
 data[f'v{i}']=v;data[f'f{i}']=f
np.savez(out,**data)
if out.stem=='V13':
 o=bpy.data.objects['V07_LidContact']
 np.savez(out.with_name('g.npz'),**{g.name:np.array([v.index for v in o.data.vertices if any(w.group==g.index and w.weight>.5 for w in v.groups)]) for g in o.vertex_groups if 'Eyelid' in g.name})
