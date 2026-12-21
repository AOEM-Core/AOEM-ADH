"""Independent Blender BVH brackets on in-memory triangle arrays only."""
import sys,csv,json
import numpy as np
from pathlib import Path
from mathutils.bvhtree import BVHTree

app,base,sel,out=map(Path,sys.argv[sys.argv.index('--')+1:])
raw=(app/'YA14.bin').read_bytes()
n,m=np.frombuffer(raw,'<i4',2)
quad=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
tri=quad[:,[0,1,2,0,2,3]].reshape(-1,3)
model=np.load(base/'gnm-v4/gnm_head.npz')
g=dict(zip(model['vertex_group_names'],model['vertex_groups'][:,np.load(sel)]>.5))
skin=(np.fromfile(app/'regions.bin','u1',offset=32)[tri]&1).all(1)
socket=g['eye_sockets'][tri].any(1)&~g['eyes'][tri].any(1)
fixed=tri[skin|socket]
dense=np.fromfile(app/'dense.raw','<f4').reshape(3,101,n,3)[0]
factor=json.loads((out/'scale.json').read_text())['model_mm_per_u']
rows=list(csv.DictReader((out/'clearance.csv').open()))
assert len(rows)==404
step=.001/factor
tests=[]
for i,v in enumerate(dense):
    tissue=BVHTree.FromPolygons(v.tolist(),fixed.tolist(),all_triangles=True)
    for side,tag in [('L','left_eye'),('R','right_eye')]:
        eye=tri[(g[tag]&g['eye_exteriors'])[tri].all(1)]
        ids,faces=np.unique(eye,return_inverse=True)
        faces=faces.reshape(-1,3).tolist()
        cloud=v[ids].astype(float)
        def overlap(delta):
            other=BVHTree.FromPolygons((cloud+delta).tolist(),faces,all_triangles=True)
            return len(tissue.overlap(other))
        assert overlap(0)==0
        for direction in ['front','virtual']:
            row=next(r for r in rows if r['side']==side and int(r['blink'])==i and r['direction']==direction)
            q=np.array([float(row['end_'+k])-float(row['start_'+k]) for k in 'xyz'])
            width=np.linalg.norm(q)
            assert abs(width-float(row['gap_u']))<1e-7
            below=overlap(q*(1.-step/width));above=overlap(q*(1.+step/width))
            tests.append((i,side,direction,below,above))
with (out/'brackets.csv').open('w',newline='') as fp:
    w=csv.writer(fp)
    w.writerow('blink side direction pairs_below pairs_above'.split())
    w.writerows(tests)
failed=[row for row in tests if row[3] or not row[4]]
print('Blender BVH +/-0.001 model mm',len(tests),'failed',len(failed),failed[:5])
if failed:raise ValueError('bracket verification failed')
