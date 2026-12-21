"""Read a static evaluated Blender head with its original two-level subdivision cage.

Run in a separate background process. No scene, mesh or rig is saved.
"""
from pathlib import Path
import sys
import argparse
import bpy
import numpy as np


def array(items, field, shape, dtype='i'):
    values = np.empty(shape, dtype=dtype)
    items.foreach_get(field, values.ravel())
    return values


def paths(base, fine):
    # Blender's baked CCG numbering stores original vertices first and then
    # 3 samples per original edge. Recover orientation from actual adjacency.
    n = len(base.vertices)
    e = array(base.edges, 'vertices', (len(base.edges), 2))
    middle = np.arange(n, n+3*len(e), dtype='i').reshape(-1, 3)
    edges = array(fine.edges, 'vertices', (len(fine.edges), 2))
    def keys(pairs):
        a, b = np.sort(pairs.astype('int64'), axis=1).T
        return a*len(fine.vertices)+b
    known = keys(edges)
    flip = ~np.isin(keys(np.c_[e[:,0],middle[:,0]]), known)
    middle[flip] = middle[flip, ::-1]
    points = np.c_[e[:,0], middle, e[:,1]]
    wire = np.stack([points[:,:-1],points[:,1:]], axis=-1).reshape(-1,2)
    if (not np.isin(keys(wire), known).all() or
            len(np.unique(keys(wire))) != 4*len(e) or
            len(fine.polygons) != 4*len(base.loops)):
        raise ValueError("Unsupported subdivision order or absent cage paths")
    return wire


def surface(obj, size):
    m = obj.data
    if len(m.loops) != size*len(m.polygons) or any(len(f.vertices)!=size for f in m.polygons):
        raise ValueError("Unexpected polygon type")
    f = array(m.loops,'vertex_index',(len(m.polygons),size))
    co = array(m.vertices,'co',(len(m.vertices),3),'f')
    mat = np.array(obj.matrix_world)
    p = co @ mat[:3,:3].T + mat[:3,3]
    return p[:,[0,2,1]] * [1,1,-1], f


def extract(args):
    if args.output.exists():
        raise FileExistsError(args.output)
    s = bpy.context.scene
    s.frame_set(args.frame)
    dg = bpy.context.evaluated_depsgraph_get()
    base = s.objects[args.control].data
    ref = [[int(t.split('/')[0])-1 for t in l.split()[1:]]
           for l in args.original.read_text().splitlines() if l.startswith('f ')]
    if [list(f.vertices) for f in base.polygons] != ref:
        raise ValueError("The cage does not match the original ordered OBJ topology")
    obj = s.objects[args.head].evaluated_get(dg)
    wire = paths(base, obj.data)
    head, quads = surface(obj,4)
    parts, triangles = [head], []
    for name in args.eyes:
        v, t = surface(s.objects[name].evaluated_get(dg),3)
        triangles.append(t+sum(map(len,parts)))
        parts.append(v)
    if s.unit_settings.system!='METRIC':
        raise ValueError("Expected a metric scene")
    mm = s.unit_settings.scale_length*1000.
    points = np.vstack(parts)*mm
    # Alignment for inspection only. Preserve scale and every interpoint distance.
    with np.load(args.compare,allow_pickle=False) as other:
        p = other['fit']
        unit = float(other['mm'])
        origin = p[p[:,2].argmax()]
    tip = points[head[:,2].argmax()]
    fit = (points-tip)/unit+origin
    assert np.max(abs((fit-origin)*unit+tip-points))<1e-9
    print('frame', args.frame,'cage',len(base.vertices),len(base.polygons),
          'edges',len(base.edges),'edge segments',len(wire),'quads',len(quads),
          'globe triangles',sum(map(len,triangles)),'mm/u',unit,'tip',tip,'target',origin)
    np.savez(args.output, fit=fit, q=quads, extra=np.vstack(triangles), cage=wire,
             mm=unit, tip=tip, origin=origin, frame=args.frame,
             counts=np.array(list(map(len,parts))), world_mm=points)


if __name__=='__main__':
    cli=argparse.ArgumentParser()
    cli.add_argument('original',type=Path)
    cli.add_argument('compare',type=Path)
    cli.add_argument('output',type=Path)
    cli.add_argument('frame',type=int)
    cli.add_argument('control')
    cli.add_argument('head')
    cli.add_argument('eyes',nargs=2)
    extract(cli.parse_args(sys.argv[sys.argv.index('--')+1:]))
