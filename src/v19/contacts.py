"""Blender background script. Supply template NPZ and optional packed-index NPY after --."""
import sys
import csv
import numpy as np
from mathutils.bvhtree import BVHTree

args = sys.argv[sys.argv.index('--')+1:]
n = np.load(args[0])
data = np.load('local.npz')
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
with open('contacts.csv','x',newline='') as file:
    w = csv.writer(file)
    w.writerow(['pose']+['/'.join(pair) for pair in pairs])
    for index,v in enumerate(data['mesh']):
        vertices = v.tolist()
        trees = {x:BVHTree.FromPolygons(vertices,f,all_triangles=True) for x,f in faces.items()}
        w.writerow([index]+[sum((x!=y or i<j) and set(faces[x][i]).isdisjoint(faces[y][j])
                                for i,j in trees[x].overlap(trees[y])) for x,y in pairs])
