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
def loop(e):
    seen=set()
    todo=[e]
    while todo:
        e=todo.pop()
        if e in seen:continue
        seen.add(e)
        for i in adj[e]:
            other=tuple(sorted(set(q[i])-set(e)))
            if len(other)==2:todo.append(other)
    return seen

for s,r,_ in rings:
    for k in (3,4,5,6,7):
        print(k,[j for j in range(1,16) if len(adj[edge(r[k,j],r[k+1,j])])==2],v[r[k,2:15],1].round(1))
    for j in [2,3,12,13,14]:
        print(j,v[r[3:6,j]].round(1))
