"""Static surface study. Inputs and calibrated camera tables are local."""
from pathlib import Path
import sys,numpy as np,csv,json
from PIL import Image,ImageDraw,ImageFont
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera,load,inputs,visible,matrix
app,sel,model,old,font,_,_,refs,dest=map(Path,sys.argv[1:10])
base=model.parent.parent
v46,face,eye,g,group,ids=load(app,base,sel)
mm=json.loads((old/'scale.json').read_text())['model_mm_per_u']
study=np.load(dest.parent/'v66/profile.npz')
v=study['fit']
q=study['q']
f=study['f']

skin=(np.fromfile(app/'regions.bin','u1',offset=32)[f]&1).all(1)
socket=g['eye_sockets'][f].any(1)&~g['eyes'][f].any(1)&~skin
ch=json.loads((app/'socket.json').read_text())['chart']
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v48/studio'))
from support import strips
rings=list(strips(app))

def cut(mesh,x,face=face):
    U=mesh[face]
    V=np.roll(U,1,axis=1)
    mask=(U[:,:,0]>x)!=(V[:,:,0]>x)
    u,b=U[mask],V[mask]
    return (u+(b-u)*((x-u[:,0])/(b[:,0]-u[:,0]))[:,None]).reshape(-1,2,3)
def depth(seg,y):
    l,h=seg.transpose(1,0,2)
    ok=(l[:,1]>y)!=(h[:,1]>y)
    l,h=l[ok],h[ok]
    if not ok.any():return np.nan
    return np.max(l[:,2]+(h[:,2]-l[:,2])*(y-l[:,1])/(h[:,1]-l[:,1]))

from collections import defaultdict
adj=defaultdict(list)
def edge(a,b):return tuple(sorted((int(a),int(b))))
for i,row in enumerate(q):
    for a,b in zip(row,np.roll(row,-1)):adj[edge(a,b)].append(i)

L={frozenset(row):i for i,row in enumerate(q)}

def grow(r):
    start=set(r[1])
    mask=set(r[0])
    faces=set()
    for k in range(12):
        faces.update(i for i,row in enumerate(q) if start.intersection(row) and not mask.intersection(row))
        start=set(q[list(faces)].ravel())
        bnd=defaultdict(set)
        for i in faces:
            for a,b in zip(q[i],np.roll(q[i],1)):
                if a in set(r[1]) and b in set(r[1]):continue
                if len(set(adj[edge(a,b)])&faces)==1:
                    bnd[a].add(b);bnd[b].add(a)
        yield faces.copy(),bnd

def order(D,start):
    ring=[start]
    while True:
        choices=D[ring[-1]]-set(ring)
        if not choices:break
        ring.append(min(choices,key=lambda j:-v[j,1]))
    assert len(ring)==len(D) and ring[0] in D[ring[-1]]
    return np.array(ring)

for s,r,_ in rings:
    print(r[0]);print(v[r[0,14:24]].round(1))
P=np.load(dest/'patch.npz')
p=P['fit'][P['q'][-812:]]
for i in [0,36,388,394,402,606]:print(i,p[i].round(1))
