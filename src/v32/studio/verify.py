"""Blender background script. Supply template NPZ and optional packed-index NPY after --."""
from pathlib import Path
import sys
import csv
import numpy as np
from mathutils.bvhtree import BVHTree

args = sys.argv[sys.argv.index('--')+1:]
n = np.load(args[0])
raw=Path('YA14.bin').read_bytes()
nverts,m,k,l=map(int,np.frombuffer(raw,'<i4',4))
quads=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
meshes=np.fromfile('contacts.raw','<f4').reshape(52,nverts,3)
assert np.isfinite(meshes).all()
data={'q':quads,'t':quads[:,[0,1,2,0,2,3]].reshape(-1,3),'mesh':meshes}
groups = dict(zip(n['vertex_group_names'], n['vertex_groups']>.5))
q = n['quads']
if len(args)>1:
    sel = np.load(args[1])
else:
    v = n['template_vertex_positions']
    l,r = [v[groups['pupils'] & groups[side+'_eye']].mean(0) for side in ['left','right']]
    v = (v-(l+r)*.5)/(l-r)[0]*90
    a,b,c,d = np.stack([v[:,1],v[:,2],v[:,0]**2,v[:,2]**2])[:,q].mean(2)
    level = a-.175*b-.0027*c-.0014*d
    selected = q[np.sort(np.argpartition(level,-15389)[-15389:])]
    sel = np.unique(selected)
    assert np.array_equal(sel[data['q']], selected)
assert set(map(tuple,sel[data['q']])) <= set(map(tuple,q))
pairs = [('skin_exterior',x) for x in ['eye_exteriors','eye_interiors','teeth','gums','skin_exterior']]
pairs += [('upper_lip','lower_lip'),('teeth','tongue')]
t = data['t']
faces = {x:t[groups[x][sel][t].all(1)].tolist() for pair in pairs for x in pair}
print('faces', {x:len(f) for x,f in faces.items()})
with open('contacts.csv','w',newline='') as file:
    w = csv.writer(file)
    w.writerow(['pose']+['/'.join(pair) for pair in pairs])
    for index,v in enumerate(data['mesh']):
        vertices = v.tolist()
        trees = {x:BVHTree.FromPolygons(vertices,f,all_triangles=True) for x,f in faces.items()}
        w.writerow([index]+[sum((x!=y or i<j) and set(faces[x][i]).isdisjoint(faces[y][j])
                                for i,j in trees[x].overlap(trees[y])) for x,y in pairs])


z=np.loadtxt('contacts.csv',delimiter=',',skiprows=1)[:,1:].reshape(26,2,-1)
print('pairs',z[:24].sum(0),'affected',(z[:24]>0).sum(0))
print('peak',np.linalg.norm(meshes[1::2]-meshes[::2],axis=2).max(1).round(2))
print('combos',z[24:])
