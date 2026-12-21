"""Build a local binding registry from matching GNM v4 data and GLR metadata."""
import json
"""Build local semantic labels. Run beside YA14.bin with template NPZ, optional vertex mapping NPY."""
import numpy as np
import sys, hashlib
from pathlib import Path
meta=Path(sys.argv[1]);args=sys.argv[2:]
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

lm=json.loads(meta.read_text())['signatures'][0]['tasks'][0]['landmarks']
idx=np.array(lm['landmark_indices'],int)
assert len(idx)==len(set(idx))==729 and len(lm['connectivity'])==637
mirror=n['mirror_indices'].astype(int)
assert np.array_equal(mirror[mirror],np.arange(len(mirror)))
back=np.full(len(mirror),-1,int);back[sel]=np.arange(nverts)
packed=back[idx]
tri=data['q'][:,[0,1,2,0,2,3]].reshape(-1,3)
faces=np.full(nverts,-1,int)
for t,face in enumerate(tri):faces[face]=t
assert min(faces)>=0
lookup={int(i):j for j,i in enumerate(idx)}
def region(i):
    for name,key in [('tongue','tongue'),('teeth','teeth'),('eyes','globe'),('ears','ears'),('upper_lip','lips'),('lower_lip','lips'),('orbital_region','eyes'),('brow_region','brows'),('nose_region','nose'),('lip_region','lips'),('chin_region','jaw'),('cheek_region','cheeks'),('zygomatic_region','cheeks'),('infraorbital_region','cheeks'),('parotid_region','jaw')]:
        if any(mask[i] for tag,mask in groups.items() if (tag==name or (name.endswith("_region") and tag.endswith("_"+name)))):return key
    if not groups['skin_exterior'][i]:return 'interior'
    return 'skull' if back[i]>=0 else 'outside'
def binding(i):
    t=faces[i]
    return dict(triangle=int(t),bary=(tri[t]==i).astype(int).tolist())
points=[]
for j,original in enumerate(idx):
    i=packed[j];group=region(original)
    can=bool(i>=0 and (groups['skin_exterior'][original] or groups['tongue'][original]))
    partner=lookup.get(int(mirror[original]))
    record=dict(id=f'glr.{j}',source='GLR-v4',index=j,vertex=int(original),packed=int(i),
                group=group,kind='control' if can else 'observation',editable=can,
                label=group+' '+str(j),object='head',radius=dict(eyes=7,lips=6,nose=7,tongue=6).get(group,13),
                falloff='smoothstep',confidence=None,dof=['screen','depth','normal'] if can else [],
                mirror='' if partner is None else f'glr.{partner}')
    if i>=0:record.update(binding(i))
    points.append(record)
for j,i in enumerate(np.frombuffer(raw,'<i4',30,16+16*m)):
    points.append(dict(id=f'base.{j}',source='ADH',group='base',kind='control',editable=True,
                       object='head',label='Base '+str(j),packed=int(i),radius=20,**binding(i)))
# Conservative seams inferred on this topology. Distances in template metres.
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
a,b=np.unique(np.stack((data['q'],np.roll(data['q'],-1,1)),2).reshape(-1,2),axis=0).T
xyz=n['template_vertex_positions'][sel]
net=csr_matrix((np.linalg.norm(xyz[a]-xyz[b],axis=1),(a,b)),shape=(nverts,nverts))
def distance(ids):
    seeds=idx[ids]
    return dijkstra(net,directed=False,indices=back[np.r_[seeds,mirror[seeds]]],min_only=True)
up=distance([170,171,172,173,174,183,184,185])
lo=distance([176,177,178,179,180,181,182,201])
zones=np.where(np.minimum(up,lo)<.008,np.where(up<lo,1,2),0)
zones[groups['nose_region'][sel]&~groups['skin_exterior'][sel]]=3
Path("tongue.bin").write_bytes(hashlib.sha256(raw).digest()+groups['tongue'][sel].astype('u1').tobytes())
out=dict(zones=zones.tolist(),base=hashlib.sha256(raw).hexdigest(),points=points,mirror=back[mirror[sel]].tolist(),
         graph=[[r['first'],r['second']] for r in lm['connectivity']])
Path('registry.json').write_text(json.dumps(out,separators=(',',':')))
from collections import Counter
print('direct',sum(packed>=0),'editable',sum(x['editable'] for x in points[:729]),'missing',sum(packed<0))
print(Counter((e['group'],e['editable']) for e in points[:729]))
