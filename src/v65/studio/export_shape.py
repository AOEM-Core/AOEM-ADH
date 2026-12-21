from pathlib import Path
import bpy,sys,numpy as np
from mathutils.bvhtree import BVHTree
out=Path(sys.argv[-1])
a=np.load(out/'profile.npz')
f,q,mm=a['f'],a['q'],a['mm']
def pairs(x):
    tree=BVHTree.FromPolygons(x.tolist(),f.tolist(),all_triangles=True)
    return {(i,j) for i,j in tree.overlap(tree) if i<j and not set(f[i]).intersection(f[j])}
def norm(x):
    i,j,k=x[f].transpose(1,0,2)
    return np.cross(j-i,k-i)
import csv
before,after=a['original'],a['fit']
edges=np.column_stack((q.ravel(),np.roll(q,1,axis=1).ravel()))
def length(p):return np.linalg.norm(p[edges[:,0]]-p[edges[:,1]],axis=1)

added=pairs(after)-pairs(before)
print('added',len(added),'total',len(pairs(after)))
for i,j in sorted(added)[:2]:print(before[f[[i,j]]].mean(1))
ratio=(norm(before)*norm(after)).sum(1)/(norm(before)**2).sum(1)
print('area',ratio.min(),'edge',(length(after)/length(before)).max())

assert not added and ratio.min()>0
target=out/'Profile-65.blend'
assert not target.exists()
bpy.ops.wm.read_factory_settings(use_empty=True)
scene=bpy.context.scene
scene.unit_settings.system='METRIC'
scene.unit_settings.scale_length=.001
mesh=bpy.data.meshes.new('Neutral')
points=after[:,[0,2,1]]*[mm,-mm,mm]
mesh.from_pydata(points.tolist(),[],q.tolist())
mesh.update()
mesh.polygons.foreach_set('use_smooth',np.ones(len(mesh.polygons),dtype=bool))
obj=bpy.data.objects.new('V14.65 static profile study',mesh)
scene.collection.objects.link(obj)
bpy.context.view_layer.objects.active=obj
obj.select_set(True)
from mathutils import Quaternion
for area in bpy.context.screen.areas:
    if area.type=='VIEW_3D':
        view=area.spaces.active
        view.overlay.show_overlays=False
        view.shading.type='SOLID'
        view.shading.color_type='SINGLE'
        view.shading.single_color=(.83,.83,.83)
        region=view.region_3d
        region.view_rotation=Quaternion((0,0,1),-np.pi/2) @ Quaternion((1,0,0),np.pi/2)
        region.view_location=(0,-9,-7)
        region.view_distance=130
        region.view_perspective='ORTHO'
bpy.ops.wm.save_as_mainfile(filepath=str(target.resolve()))
bpy.ops.wm.open_mainfile(filepath=str(target.resolve()))
arr=np.empty(points.shape,dtype=np.float32)
bpy.context.scene.objects[0].data.vertices.foreach_get('co',arr.ravel())
np.testing.assert_allclose(arr,points,atol=.00005)
print('static mesh verified')
