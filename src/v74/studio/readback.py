"""Validate the evaluated, float-stored static Blender scene. No writes to the scene."""
import json
import sys
from pathlib import Path

import bpy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'v73/studio'))
from audit import bvh, classify, seam_stars, segment_hits, SHRINK, EPS_MM
from check import folds


def geometry(name):
    obj = bpy.data.objects[name].evaluated_get(bpy.context.evaluated_depsgraph_get())
    matrix = np.array(obj.matrix_world)
    p = np.empty((len(obj.data.vertices), 3), dtype='f4')
    obj.data.vertices.foreach_get('co', p.ravel())
    v = p @ matrix[:3,:3].T + matrix[:3,3]
    obj.data.calc_loop_triangles()
    faces = np.empty((len(obj.data.loop_triangles),3), dtype='i4')
    obj.data.loop_triangles.foreach_get('vertices', faces.ravel())
    return v[:,[0,2,1]]*[1000.,1000.,-1000.], faces


def assess(data):
    p, tri = geometry('Head')
    a, ia = geometry('Eye.01')
    b, ib = geometry('Eye.02')
    q = data['q']
    actual = np.vstack([p,a,b])
    if actual.shape != data['world_mm'].shape or not np.isfinite(actual).all():
        raise ValueError('Invalid evaluated coordinates')
    diff = np.linalg.norm(actual-data['world_mm'], axis=1)
    if diff.max() > 2.e-5:
        raise ValueError('Scene differs from registered snapshot')
    origin = np.vstack([a,b]).mean(0)
    eye = bvh(np.vstack([a,b])-origin,np.vstack([ia,ib+len(a)]))
    contact = data['contact']
    stars = seam_stars(tri,*contact)
    checks, raw = classify(p-origin,tri,contact,stars)
    # Also repeat the inset check in double precision on the actual
    # triangulation, retaining the original BVH result.
    ids = np.array(sorted(stars | raw)).T
    inside = p[tri[ids]]-origin
    inside += SHRINK*(inside.mean(axis=2,keepdims=True)-inside)
    hits = np.zeros(ids.shape[1],bool)
    for x,y in (inside, inside[::-1]):
        for hit,_ in segment_hits(x,y):
            hits |= hit
    all_faces = np.arange(len(q))
    output = dict(frame=int(data['frame']), quads=len(q), triangles=len(tri),
                  max_read_error_mm=float(diff.max()),
                  folded=len(folds(p[q], all_faces)),
                  other_diagonal=len(folds(p[np.roll(q,-1,axis=1)], all_faces)),
                  eye_hits=len(bvh(p-origin,tri).overlap(eye)),
                  gap_max_mm=float(np.linalg.norm(p[contact[0]]-p[contact[1]],axis=1).max()),
                  inset_double_hits=int(hits.sum()), pairs=checks)
    print(json.dumps(output, indent=2, allow_nan=False))
    if (output['folded'] or output['other_diagonal'] or output['eye_hits'] or
        output['gap_max_mm'] > EPS_MM or checks['unsafe_pairs'] or hits.any()):
        raise ValueError('Review rounded scene')


if __name__ == '__main__':
    with np.load(sys.argv[sys.argv.index('--')+1],allow_pickle=False) as data:
        assess(data)
