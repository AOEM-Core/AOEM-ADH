"""Build local semantic labels. Run beside YA14.bin with template NPZ, optional vertex mapping NPY."""
import numpy as np
import sys, hashlib
from pathlib import Path
args=sys.argv[1:]
raw=Path('YA14.bin').read_bytes()
nverts,m,k,l=map(int,np.frombuffer(raw,'<i4',4))
data={'q':np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)}
n = np.load(args[0])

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
names=['skin_exterior','eye_exteriors','eye_interiors','upper_lip','lower_lip','teeth','gums','lower_teeth_and_gums']
labels=sum(groups[name][sel].astype(np.uint8)*(1<<i) for i,name in enumerate(names))
Path('regions.bin').write_bytes(hashlib.sha256(raw).digest()+labels.astype('u1').tobytes())
