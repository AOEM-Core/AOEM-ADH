"""Attach an editable polygon cage to a clean static profile in Blender.

Run in a fresh background process. Inputs after -- are the evaluated patch
archive, ordered coarse OBJ and a new destination .blend. Requires Blender 5.3.
"""
from pathlib import Path
import os
import sys
import tempfile

import bmesh
import bpy
import numpy as np

BIND = 'CageOrigin'
PIN = 'ContactPin'
CAGE = 'EditCage'
LINES = 'SurfaceLines'


def require(value, reason):
    if not value:
        raise ValueError(reason)


def read(items, key, size, dtype='i'):
    a = np.empty((len(items), size), dtype=dtype)
    items.foreach_get(key, a.ravel())
    return a


def points(obj):
    return read(obj.data.vertices, 'co', 3, 'f')


def evaluated(obj):
    bpy.context.view_layer.update()
    return obj.evaluated_get(bpy.context.evaluated_depsgraph_get())


def ordered(mesh, q):
    return (len(mesh.polygons) == len(q) and
            np.array_equal(read(mesh.loops, 'vertex_index', 1).ravel(), q.ravel()) and
            np.all(read(mesh.polygons, 'loop_total', 1) == q.shape[1]))


def attr(mesh, name, kind, field, values):
    a = mesh.attributes.new(name, kind, 'POINT')
    require(a.name == name, 'Attribute already present')
    a.data.foreach_set(field, np.ascontiguousarray(values).ravel())


def load(patch, obj, edited=False):
    with np.load(patch, allow_pickle=False) as data:
        q, paths, contact = data['q'], data['cage'], data['contact']
        charts = np.concatenate([data['charts'][:, :data['lower'].shape[1]], data['lower']])
        columns = data['world_mm'][:, [0, 2, 1]] * [.001, -.001, .001]
        sizes = data['counts']
    require(columns.shape == (sum(sizes), 3) and np.isfinite(columns).all(), 'Invalid points')
    require(sizes.shape == (3,) and q.ndim == 2 and q.shape[1] == 4, 'Invalid topology')
    require(contact.ndim == 2 and contact.shape[0] == 2 and contact.size and
            contact.min() >= 0 and contact.max() < sizes[0] and
            len(np.unique(contact)) == contact.size and
            np.max(np.linalg.norm(np.diff(columns[contact], axis=0),axis=-1)) < 1e-7,
            'Expected separate closed contact paths')
    paths = paths.reshape(-1, 4, 2)
    edges = paths[:, [0, -1], [0, 1]]
    n = int(edges.max()) + 1
    faces = [[int(x.split('/')[0]) - 1 for x in line.split()[1:]]
             for line in obj.read_text(encoding='utf-8-sig').splitlines() if line.startswith('f ')]
    require(faces and min(map(min, faces)) == 0 and max(map(max, faces)) == n - 1 and
            sum(map(len, faces)) * 4 == len(q), 'Coarse topology mismatch')
    require(np.array_equal(paths[:, :-1, 1], paths[:, 1:, 0]), 'Broken edge paths')
    head = bpy.data.objects['Head']
    require(len(bpy.data.objects) == (5 if edited else 3) and ordered(head.data, q) and
            np.array_equal(np.array(head.matrix_world), np.eye(4)), 'Need a clean static profile')
    for name, xyz in zip(('Head','Eye.01','Eye.02'), np.split(columns, np.cumsum(sizes)[:-1])):
        part = bpy.data.objects[name]
        m = np.array(part.matrix_world)
        require(len(part.modifiers) == int(edited and name == 'Head') and not part.animation_data and not part.data.shape_keys and
                np.allclose(points(part) @ m[:3,:3].T + m[:3,3], xyz, rtol=0., atol=3e-8),
                'Wrong or modified source profile')
    marked = np.empty(len(head.data.edges), dtype=bool)
    head.data.attributes['ControlCage'].data.foreach_get('value', marked)
    pairs = read(head.data.edges, 'vertices', 2)[marked]
    def keys(p):
        a, b = np.sort(p.reshape(-1, 2).astype('int64'), axis=1).T
        return np.sort(a * len(head.data.vertices) + b)
    require(np.array_equal(keys(pairs), keys(paths)), 'Cage edge set mismatch')
    return q, edges, faces, contact, charts, points(head)


def create_cage(edges, faces, contact, charts, rest):
    n = int(edges.max()) + 1
    mesh = bpy.data.meshes.new(CAGE)
    mesh.from_pydata(rest[:n].tolist(), edges.tolist(), faces)
    mesh.update()
    for table in (mesh.vertices,mesh.edges,mesh.polygons):
        table.foreach_set('select',np.zeros(len(table),dtype=bool))
    require(np.array_equal(edges, read(mesh.edges, 'vertices', 2)) and
            [list(f.vertices) for f in mesh.polygons] == faces, 'Coarse mesh indexing changed')
    cage = bpy.data.objects.new(CAGE, mesh)
    bpy.context.scene.collection.objects.link(cage)
    cage.display_type = 'WIRE'
    cage.show_all_edges = True
    cage.hide_render = True
    cage.lock_location = cage.lock_rotation = cage.lock_scale = (True, True, True)
    attr(mesh, BIND, 'FLOAT_VECTOR', 'vector', rest[:n])
    for i, indices in enumerate(charts):
        ids = indices[::4,::4].ravel()
        require(ids.min() >= 0 and ids.max() < n, 'Off-cage chart')
        group = cage.vertex_groups.new(name=('Upper' if i < 2 else 'Lower') + '.' + ('A','B')[i%2])
        group.add(ids.tolist(), 1., 'REPLACE')
    cage.vertex_groups.new(name='Contact').add(contact[contact < n].tolist(), 1., 'REPLACE')
    pinned = np.zeros(len(rest), dtype=bool)
    pinned[contact] = True
    attr(bpy.data.objects['Head'].data, PIN, 'BOOLEAN', 'value', pinned)
    for ob in bpy.context.scene.objects:
        ob.select_set(False)
    cage.select_set(True)
    bpy.context.view_layer.objects.active = cage
    return cage


def attach(host, cage, probe=False):
    group = bpy.data.node_groups.new('Inspect subdivision' if probe else 'Cage displacement', 'GeometryNodeTree')
    for direction in ['INPUT','OUTPUT']:
        group.interface.new_socket(name='Geometry', in_out=direction, socket_type='NodeSocketGeometry')
    def make(kind, x, y, **props):
        node = group.nodes.new(kind)
        node.location = (x,y)
        for name, value in props.items():
            setattr(node,name,value)
        return node

    link = group.links.new
    base = make('NodeGroupInput', -80, 400)
    result = make('NodeGroupOutput', 740, 400)
    info = make('GeometryNodeObjectInfo', -1060, 100, transform_space='ORIGINAL')
    info.inputs['Object'].default_value = cage
    pos = make('GeometryNodeInputPosition', -1060, -200)
    split = make('GeometryNodeSubdivideMesh', -380, 100)
    split.inputs['Level'].default_value = 2
    if probe:
        # Test the exact GN subdivision used for displacement transport.
        link(info.outputs['Geometry'], split.inputs['Mesh'])
        link(split.outputs['Mesh'], result.inputs['Geometry'])
    else:
        bind = make('GeometryNodeInputNamedAttribute', -1060, -340, data_type='FLOAT_VECTOR')
        bind.inputs['Name'].default_value = BIND
        delta = make('ShaderNodeVectorMath', -830, -200, operation='SUBTRACT')
        link(pos.outputs[0], delta.inputs[0])
        link(bind.outputs[0], delta.inputs[1])
        valid = make('GeometryNodeSwitch', -620, -200, input_type='VECTOR')
        link(bind.outputs['Exists'], valid.inputs['Switch'])
        link(delta.outputs[0], valid.inputs['True'])
        move = make('GeometryNodeSetPosition', -610, 100)
        link(info.outputs['Geometry'], move.inputs['Geometry'])
        link(valid.outputs[0], move.inputs['Position'])
        link(move.outputs[0], split.inputs['Mesh'])
        # A zero input field remains exactly zero through linear subdivision.
        idx = make('GeometryNodeInputIndex', -300, -285)
        sample = make('GeometryNodeSampleIndex', -80, 30, data_type='FLOAT_VECTOR', domain='POINT')
        link(split.outputs['Mesh'], sample.inputs['Geometry'])
        link(pos.outputs[0], sample.inputs['Value'])
        link(idx.outputs[0], sample.inputs['Index'])
        count = make('GeometryNodeAttributeDomainSize', -110, -285, component='MESH')
        link(split.outputs['Mesh'], count.inputs['Geometry'])
        same = make('FunctionNodeCompare', 100, -285, data_type='INT', operation='EQUAL')
        link(count.outputs['Point Count'], same.inputs['A'])
        same.inputs['B'].default_value = len(host.data.vertices)
        locked = make('GeometryNodeInputNamedAttribute', -80, 270, data_type='BOOLEAN')
        locked.inputs['Name'].default_value = PIN
        unlock = make('FunctionNodeBooleanMath', 135, 280, operation='NIMPLY')
        link(locked.outputs['Exists'], unlock.inputs[0])
        link(locked.outputs[0], unlock.inputs[1])
        cond = make('FunctionNodeBooleanMath', 315, 260, operation='AND')
        link(unlock.outputs[0], cond.inputs[0])
        link(same.outputs[0], cond.inputs[1])
        apply = make('GeometryNodeSetPosition', 525, 400)
        link(base.outputs['Geometry'], apply.inputs['Geometry'])
        link(cond.outputs[0], apply.inputs['Selection'])
        link(sample.outputs[0], apply.inputs['Offset'])
        link(apply.outputs[0], result.inputs['Geometry'])
    mod = host.modifiers.new('Cage displacement', 'NODES')
    mod.node_group = group
    return mod


def create_lines(head):
    # A separate display layer follows the actual curved high-resolution
    # edges. It does not participate in the deformation dependency graph.
    lines = bpy.data.objects.new(LINES, bpy.data.meshes.new(LINES))
    bpy.context.scene.collection.objects.link(lines)
    lines.display_type = 'WIRE'
    lines.hide_render = lines.hide_select = True
    tree = bpy.data.node_groups.new('Display marked edges', 'GeometryNodeTree')
    tree.interface.new_socket(name='Geometry', in_out='OUTPUT', socket_type='NodeSocketGeometry')
    info = tree.nodes.new('GeometryNodeObjectInfo')
    info.inputs['Object'].default_value = head
    info.location = (-400,120)
    attr = tree.nodes.new('GeometryNodeInputNamedAttribute')
    attr.data_type = 'BOOLEAN'
    attr.inputs['Name'].default_value = 'ControlCage'
    attr.location = (-400,-170)
    keep = tree.nodes.new('GeometryNodeSeparateGeometry')
    keep.domain = 'EDGE'
    keep.location = (-110,120)
    end = tree.nodes.new('NodeGroupOutput')
    end.location = (140,120)
    tree.links.new(info.outputs['Geometry'], keep.inputs['Geometry'])
    tree.links.new(attr.outputs[0], keep.inputs['Selection'])
    tree.links.new(keep.outputs['Selection'], end.inputs['Geometry'])
    lines.modifiers.new('Actual surface edges', 'NODES').node_group = tree


def verify_lines(head, xyz):
    lines = evaluated(bpy.data.objects[LINES])
    marked = read(head.data.attributes['ControlCage'].data,'value',1,bool).ravel()
    original = read(head.data.edges,'vertices',2)[marked]
    indices = np.unique(original)
    pairs = read(lines.data.edges,'vertices',2)
    require(np.array_equal(points(lines),xyz[indices]) and not len(lines.data.polygons) and
            np.array_equal(indices[pairs],original),'Surface line overlay mismatch')


def check_subdivision(head, cage, q, edges, rest):
    mod = attach(head, cage, True)
    proxy = evaluated(head)
    n = len(cage.data.vertices)
    coords = points(proxy)
    require(ordered(proxy.data,q) and len(coords) == len(rest) and
            np.array_equal(coords[:n], rest[:n]), 'Subdivision indexing mismatch')
    # Each fine path must sample its two declared endpoints in order.
    a,b = rest[edges.T]
    expected = np.linspace(a,b,5,axis=1)[:,1:-1]
    path_error = np.max(abs(expected.reshape(-1,3) - coords[n:n+3*len(edges)]))
    require(path_error < 5.e-8, 'Subdivision edge positions differ')
    print('GN subdivision verified', len(q), 'ordered quads, edge error mm', path_error*1000)
    tree = mod.node_group
    head.modifiers.remove(mod)
    bpy.data.node_groups.remove(tree)


def verify(data):
    q, edges, faces, contact, charts, rest = data
    lines = bpy.data.objects[LINES]
    hidden = lines.hide_get()
    lines.hide_set(False)
    cage = bpy.data.objects[CAGE]
    head = bpy.data.objects['Head']
    mesh = cage.data
    n = len(mesh.vertices)
    require(len(bpy.data.objects) == 5 and not bpy.data.actions and not bpy.data.texts and
            cage.hide_render and cage.display_type == 'WIRE' and
            bpy.context.view_layer.objects.active == cage, 'Unexpected scene setup')
    require(np.array_equal(edges, read(mesh.edges,'vertices',2)) and
            [list(f.vertices) for f in mesh.polygons] == faces and
            np.array_equal(points(cage),rest[:n]),'Coarse geometry changed')
    require(np.array_equal(read(mesh.attributes[BIND].data,'vector',3,'f'), rest[:n]),
            'Changed cage origin')
    pinned = np.zeros(len(rest),dtype=bool)
    pinned[contact] = True
    require(np.array_equal(read(head.data.attributes[PIN].data,'value',1,bool).ravel(),pinned),
            'Changed contact pins')
    before = evaluated(head)
    require(ordered(before.data,q) and np.array_equal(points(before),rest),
            'Nonzero deformation at rest')
    verify_lines(head,rest)
    eyes = [bpy.data.objects[k] for k in ('Eye.01','Eye.02')]
    eye_rest = [points(evaluated(eye)) for eye in eyes]
    # Probe one interior control on each chart. The expected support of a
    # linear subdivision basis function is a bilinear tent over four quads.
    bpy.ops.object.mode_set(mode='EDIT')
    bm = bmesh.from_edit_mesh(mesh)
    bm.verts.ensure_lookup_table()
    require(not any(v.select for v in bm.verts), 'Unexpected active edits')
    def update():
        bmesh.update_edit_mesh(mesh, loop_triangles=False, destructive=False)
        return points(evaluated(head))

    offsets = np.arange(-4,5)
    tent = np.maximum(0.,1.-abs(offsets)/4.)
    weights = np.outer(tent,tent)
    for i,grid in enumerate(charts):
        v, u = 12, (grid.shape[1]//8)*4
        index = int(grid[v,u])
        tile = grid[v-4:v+5,u-4:u+5]
        bm.verts[index].co.y -= .0001
        actual = update()
        verify_lines(head,actual)
        expected = rest.copy()
        expected[tile,1] -= .0001*weights
        delta = np.max(abs(actual-expected))*1000
        count = np.count_nonzero(np.any(actual!=rest,axis=1))
        print('Chart', i, 'control', index, 'moved', count, 'max error mm', delta)
        require(count == np.count_nonzero(weights) and delta < 2.e-5 and
                np.array_equal(actual[contact],rest[contact]), 'Incorrect local displacement')
        bm.verts[index].co = rest[index]
        require(np.array_equal(update(),rest),'Edit reversal failed')

    # Perturb an actual contact control. Its high-resolution positions must stay put.
    ids = contact[contact < n]
    idx = int(ids[len(ids)//2])
    bm.verts[idx].co.z += .00005
    actual = update()
    require(np.array_equal(actual[contact],rest[contact]) and not np.array_equal(actual,rest),
            'Contact lock or deformation failed')
    for eye, initial in zip(eyes,eye_rest):
        require(np.array_equal(points(evaluated(eye)),initial), 'Eye moved during edit')
    bm.verts[idx].co = rest[idx]
    update()
    bpy.ops.object.mode_set(mode='OBJECT')
    require(np.array_equal(points(cage),rest[:n]) and
            np.array_equal(points(evaluated(head)),rest), 'Restoration failed')
    lines.hide_set(hidden)
    print('Pinned vertices',contact.size,'zero movement. Eyes and restoration exact.')


def run(patch,obj,out):
    require(bpy.app.background and bpy.data.filepath, 'Use a static profile in background Blender')
    require(out.suffix.lower() == '.blend' and not os.path.lexists(out), 'Use a new .blend filename')
    data = load(patch,obj)
    q, edges, faces, contact, charts, rest = data
    cage = create_cage(edges,faces,contact,charts,rest)
    head = bpy.data.objects['Head']
    check_subdivision(head,cage,q,edges,rest)
    attach(head,cage)
    create_lines(head)
    bpy.context.view_layer.update()
    bpy.data.objects[LINES].hide_set(True)
    verify(data)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        save = str(Path(tmp)/out.name)
        require('FINISHED' in bpy.ops.wm.save_as_mainfile(filepath=save, compress=True, copy=True),
                'Cannot save')
        require('FINISHED' in bpy.ops.wm.open_mainfile(filepath=save, load_ui=True, use_scripts=False),
                'Cannot reopen')
        verify(data)
        os.link(save,out)
    print('Verified editable cage',len(np.unique(edges)),len(faces),out)


def extract(patch,obj,out):
    """Publish only the measured delta, preserving original double precision at unedited points."""
    require(bpy.app.background and bpy.data.filepath and out.suffix.lower()=='.npz'
            and not os.path.lexists(out), 'Use a new snapshot path in background Blender')
    if bpy.context.mode == 'EDIT_MESH':
        bpy.ops.object.mode_set(mode='OBJECT')
    q, edges, faces, contact, _, rest = load(patch,obj,True)
    cage,head = bpy.data.objects[CAGE],bpy.data.objects['Head']
    n = len(cage.data.vertices)
    require(not cage.modifiers and np.array_equal(np.array(cage.matrix_world), np.eye(4)) and
            np.array_equal(edges, read(cage.data.edges,'vertices',2)) and
            [list(f.vertices) for f in cage.data.polygons] == faces and
            np.array_equal(read(cage.data.attributes[BIND].data,'vector',3,'f'),rest[:n]),
            'Cage topology, frame or bind data changed')
    surface = evaluated(head)
    xyz = points(surface)
    require(ordered(surface.data,q) and xyz.shape==rest.shape and np.isfinite(xyz).all()
            and np.array_equal(xyz[contact],rest[contact]), 'Head or contact mismatch')
    anchors = np.setdiff1d(np.arange(n),contact)
    require(np.array_equal(xyz[anchors],points(cage)[anchors]),'Driver detached')
    delta = (xyz.astype(float)-rest)[:,[0,2,1]] * [1000.,1000.,-1000.]
    with np.load(patch,allow_pickle=False) as raw:
        data = dict(raw)
    data['world_mm'][:len(delta)] += delta
    data['fit'][:len(delta)] += delta / float(data['mm'])
    with out.open('xb') as f:
        np.savez(f, **data)
    print('Evaluated snapshot, moved', np.any(delta!=0,axis=1).sum(), 'max mm',
          np.linalg.norm(delta,axis=1).max(),out)


if __name__ == '__main__':
    args = sys.argv[sys.argv.index('--')+1:]
    mode = extract if args[0] == '--extract' else run
    if mode is extract:
        args = args[1:]
    mode(*(Path(v).resolve() for v in args))
