"""Factory Blender, background read-only, original scenes in metric units."""
import sys,bpy,numpy as np
from pathlib import Path
dest=Path(sys.argv[-1])
scene=bpy.context.scene
d87=dest.stem=='D87'
head=22 if d87 else 3
assert scene.unit_settings.scale_length==1
assert ('原脸' in scene.objects[head].name if d87 else scene.objects[head].name=='V07_LidContact')
series=[1,31,32,32.25,32.5,32.75,33,34] if d87 else [1,5,9]
out=dict(times=series)
for k,time in enumerate(series):
    scene.frame_set(int(time),subframe=time-int(time))
    dg=bpy.context.evaluated_depsgraph_get()
    for i in ([1,3,12,13,14,15,17,18,19,20,22] if d87 else [1,2,3]):
        o=scene.objects[i].evaluated_get(dg)
        me=o.data
        v=np.empty((len(me.vertices),3),'f')
        me.vertices.foreach_get('co',v.ravel())
        mat=np.array(o.matrix_world)
        v=(v@mat[:3,:3].T+mat[:3,3])[:,[0,2,1]]*[1000,1000,-1000]
        out[f'v{i}_{k}']=v.astype('f')
        if k==0:
            f=np.empty((len(me.loop_triangles),3),'i')
            me.loop_triangles.foreach_get('vertices',f.ravel())
            out[f'f{i}']=f
    if k:
        a=out[f'v{head}_0'];b=out[f'v{head}_{k}']
        keep=a[:,1]>a[:,1].max()-45
        x=b[keep].astype(float);y=a[keep].astype(float)
        u,_,vt=np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)))
        R=u@vt
        assert np.linalg.det(R)>0
        for key in list(out):
            if key.endswith('_'+str(k)):out[key]=((out[key]-x.mean(0))@R+y.mean(0)).astype('f')
        print(time,'cranial residual',np.linalg.norm(out[f'v{head}_{k}'][keep]-y,axis=1).mean())
    if d87:
        for i in [14,15]:
            v=out[f'v{i}_{k}'];q=v[np.abs(v[:,0]-26)<.4,1]
            print(time,i,q.min(),q.max())
np.savez(dest,**out)
