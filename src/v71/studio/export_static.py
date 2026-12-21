"""Create and reopen a clean static profile from a trusted local template.

Run in an isolated Blender background process with --disable-autoexec.
Pass -- INPUT.npz NEW.blend after -P. No animated source is saved.
"""
from collections import defaultdict
from pathlib import Path
import os
import sys
import tempfile
import bpy
import numpy as np
from mathutils import Quaternion


CAGE = 'ControlCage'
NAMES = ('Head', 'Eye.01', 'Eye.02')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(items, field, width=1, dtype='i'):
    out = np.empty((len(items), width), dtype=dtype)
    items.foreach_get(field, out.ravel())
    return out


def edge_keys(edges, n):
    lo, hi = np.sort(edges.astype('int64'), axis=1).T
    return lo * n + hi


def weights(obj):
    table = defaultdict(list)
    for v in obj.data.vertices:
        for g in v.groups:
            table[g.group, g.weight].append(v.index)
    return dict(table)


def source_data(path):
    with np.load(path, allow_pickle=False) as data:
        p, counts, q, extra, cage = (data[k] for k in ('world_mm','counts','q','extra','cage'))
    require(counts.shape == (3,) and counts.dtype.kind in 'iu' and (counts > 0).all(), 'Need a head and two eyes')
    n = int(counts[0])
    require(p.shape == (int(sum(counts)),3) and np.isfinite(p).all(), 'Invalid world coordinates')
    for values, width in ((q,4),(extra,3),(cage,2)):
        require(values.ndim == 2 and values.shape[1] == width and len(values) and
                values.dtype.kind in 'iu', 'Invalid index array')
    require(cage.min() >= 0 and cage.max() < n and (cage[:,0] != cage[:,1]).all(), 'Invalid cage')
    keys = np.sort(edge_keys(cage,n))
    require(len(np.unique(keys)) == len(keys), 'Repeated control cage edge')
    # Right / up / forward in mm to Blender X / -Y / Z in meters.
    points = p[:,[0,2,1]].astype('float64') * [.001,-.001,.001]
    cuts = np.cumsum(counts)
    parts = np.split(points, cuts[:2])
    faces = [q]
    for start, stop in zip(cuts, cuts[1:]):
        tri = extra[(extra[:,0] >= start) & (extra[:,0] < stop)]
        require(len(tri) and tri.min() >= start and tri.max() < stop, 'Eye triangles cross object boundaries')
        faces.append(tri.astype('int64') - int(start))
    require(sum(map(len, faces[1:])) == len(extra), 'Stray triangles')
    candidates = [o for o in bpy.context.scene.objects if o.type=='MESH']
    snapshots = []
    for i, (xyz, f) in enumerate(zip(parts, faces)):
        matches = [o for o in candidates if len(o.data.vertices)==len(xyz)
                   and len(o.data.polygons)==len(f)
                   and np.array_equal(read(o.data.loops,'vertex_index').ravel(), f.ravel())]
        require(len(matches)==1 or (i and matches), 'Missing or ambiguous source topology')
        obj = min(matches, key=lambda o: abs(o.matrix_world.translation.x-xyz[:,0].mean()))
        candidates.remove(obj)
        mesh = obj.data
        uvs = [(u.name, u.active, u.active_render, read(u.uv,'vector',2,'f')) for u in mesh.uv_layers]
        groups = [(g.name,g.lock_weight) for g in obj.vertex_groups]
        edges = read(mesh.edges,'vertices',2)
        if not i:
            require(np.isin(keys,edge_keys(edges,n)).all(), 'Missing cage edge in source')
        origin = np.zeros(3) if i==0 else np.asarray(obj.matrix_world.translation).copy()
        snapshots.append((xyz, f, edges, origin, uvs, groups, weights(obj)))
    return snapshots, keys


def build(parts, keys):
    # Start with a clean scene. Source actions, drivers, attributes, materials
    # and hidden datablocks cannot follow the arrays across this boundary.
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.unit_settings.system = 'METRIC'
    scene.unit_settings.scale_length = 1.
    scene.unit_settings.length_unit = 'MILLIMETERS'
    for i, (xyz, f, edges, origin, uvs, groups, table) in enumerate(parts):
        mesh = bpy.data.meshes.new(NAMES[i])
        mesh.from_pydata((xyz-origin).tolist(),edges.tolist(),f.tolist(),shade_flat=False)
        mesh.polygons.foreach_set('use_smooth',np.ones(len(f),dtype=bool))
        obj = bpy.data.objects.new(NAMES[i], mesh)
        scene.collection.objects.link(obj)
        obj.location = origin
        for name, _, _, values in uvs:
            uv = mesh.uv_layers.new(name=name,do_init=False)
            uv.uv.foreach_set('vector',values.ravel())
        for name, active, render, _ in uvs:
            if active:
                mesh.uv_layers[name].active = True
            if render:
                mesh.uv_layers[name].active_render = True
        for name, locked in groups:
            obj.vertex_groups.new(name=name).lock_weight = locked
        for (group, weight), indices in table.items():
            obj.vertex_groups[group].add(indices, weight, 'REPLACE')
        if i==0:
            marked = np.isin(edge_keys(read(mesh.edges,'vertices',2),len(xyz)),keys)
            mesh.attributes.new(CAGE,'BOOLEAN','EDGE').data.foreach_set('value',marked)
            bpy.context.view_layer.objects.active = obj
            obj.select_set(True)
        mesh.update()
    bpy.context.view_layer.update()
    xyz = parts[0][0]
    span = np.ptp(xyz,axis=0)
    center = (xyz.min(0)+xyz.max(0))*.5
    for area in bpy.context.screen.areas:
        if area.type != 'VIEW_3D':
            continue
        space = area.spaces.active
        space.lens = 50.
        space.clip_start = .0001
        space.clip_end = 10.
        space.shading.type = 'SOLID'
        space.shading.light = 'STUDIO'
        space.shading.color_type = 'SINGLE'
        space.shading.single_color = (.88,.88,.88)
        space.overlay.show_floor = False
        space.overlay.show_axis_x = False
        space.overlay.show_axis_y = False
        space.overlay.show_cursor = False
        space.overlay.show_outline_selected = False
        reg = space.region_3d
        reg.view_rotation = Quaternion((.5**.5,.5**.5,0.,0.))
        reg.view_location = center
        reg.view_distance = 1.3 * max(span[2],span[0])
        reg.view_perspective = 'ORTHO'


def verify(parts, keys):
    d = bpy.data
    require(len(d.scenes)==1 and len(d.objects)==len(d.meshes)==3 and
            not any((d.shape_keys,d.actions,d.materials,d.node_groups,d.cameras,d.lights,d.texts)),
            'Unexpected data in static scene')
    require(bpy.context.scene.unit_settings.scale_length==1., 'Unexpected world scale')
    for i, (xyz, f, _, _, uvs, groups, table) in enumerate(parts):
        obj = d.objects[NAMES[i]]
        mesh = obj.data
        require(not any((obj.animation_data,mesh.animation_data,obj.modifiers,obj.constraints,obj.parent)),
                'Object is not static')
        require(np.array_equal(read(mesh.loops,'vertex_index').ravel(), f.ravel()) and
                len(mesh.polygons)==len(f), 'Changed face order')
        require([(g.name,g.lock_weight) for g in obj.vertex_groups]==groups and weights(obj)==table,
                'Changed vertex groups')
        require([(u.name,u.active,u.active_render) for u in mesh.uv_layers]==[u[:3] for u in uvs],
                'Changed UV layers')
        for name, _, _, values in uvs:
            require(np.array_equal(read(mesh.uv_layers[name].uv,'vector',2,'f'),values), 'Changed UV data')
        mat = np.array(obj.matrix_world)
        pos = read(mesh.vertices,'co',3,'f') @ mat[:3,:3].T + mat[:3,3]
        error = np.linalg.norm(pos-xyz,axis=1).max()*1000
        require(error < .00003, 'World position mismatch')
        if i==0:
            marker = mesh.attributes[CAGE]
            require(marker.domain=='EDGE' and marker.data_type=='BOOLEAN', 'Incorrect marker type')
            edge_ids = edge_keys(read(mesh.edges,'vertices',2),len(pos))
            require(np.array_equal(np.sort(edge_ids[read(marker.data,'value',1,bool).ravel()]),keys),
                    'Changed cage paths')
        print(obj.name,len(pos),'vertices',len(f),'faces',len(uvs),'UV layers',len(groups),
              'groups, max world error mm',error)
    views = [a.spaces.active for a in bpy.context.screen.areas if a.type=='VIEW_3D']
    require(views and all(s.region_3d.view_perspective=='ORTHO' and
                          s.shading.type=='SOLID' and s.shading.color_type=='SINGLE' and
                          abs(s.region_3d.view_rotation.x-.5**.5)<1.e-5 and
                          abs(s.region_3d.view_rotation.w-.5**.5)<1.e-5 for s in views),
            'Front orthographic view lost')
    print('Reopened clean scene, verified',len(keys),'control cage segments')


def export(source, dest):
    require(bpy.app.background and bpy.data.filepath, 'Load a template in an isolated background process')
    require(dest.suffix.lower()=='.blend' and dest!=Path(bpy.data.filepath).resolve() and
            not os.path.lexists(dest), 'Output must be a new .blend file')
    parts, keys = source_data(source)
    build(parts,keys)
    # Publish only a verified file. A hard link fails if another process
    # creates the destination while Blender is running.
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        saved = str(Path(tmp)/dest.name)
        require('FINISHED' in bpy.ops.wm.save_as_mainfile(filepath=saved,compress=True,copy=True),
                'Static save failed')
        require('FINISHED' in bpy.ops.wm.open_mainfile(filepath=saved,load_ui=True,use_scripts=False),
                'Static reopen failed')
        verify(parts,keys)
        os.link(saved,dest)
    print('Wrote',dest)


if __name__=='__main__':
    export(*(Path(arg).resolve() for arg in sys.argv[sys.argv.index('--')+1:]))
