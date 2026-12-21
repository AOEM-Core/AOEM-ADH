"""Run the owner's read-only measurement script on isolated geometry in factory Blender."""
import bpy,sys,runpy,numpy as np
from pathlib import Path
script,work,app,mapping,source=map(Path,sys.argv[sys.argv.index('--')+1:])
def fit(name):
    sys.argv=[str(script),'--',str(work/(name+'.json'))]
    runpy.run_path(str(script),run_name='__main__')
if 'Globe' in bpy.context.scene.objects:
    bpy.context.view_layer.objects.active=bpy.data.objects['Globe']
    for t in [1,2,3]:
        bpy.context.scene.frame_set(t)
        fit('demo'+str(t))
else:
    model=np.load(source)
    mask=model['vertex_groups'][list(model['vertex_group_names']).index('eye_exteriors'),np.load(mapping)]>.5
    v=np.fromfile(app/'dense.raw','<f4').reshape(3,101,-1,3)[0,0]
    v13=np.load(work/'V13.npz')
    for side,label in [(1,'L'),(-1,'R')]:
        for name,p in [('V13',v13['v2_0' if side>0 else 'v1_0']),('V46',v[mask&(v[:,0]*side>0)])]:
            bpy.ops.wm.read_factory_settings(use_empty=True)
            if name=='V13':bpy.context.scene['mm_per_BU']=1.
            mesh=bpy.data.meshes.new(name)
            mesh.from_pydata(p.tolist(),[],[])
            obj=bpy.data.objects.new(name+label,mesh)
            bpy.context.collection.objects.link(obj)
            bpy.context.view_layer.objects.active=obj
            bpy.context.view_layer.update()
            fit(name+label)
