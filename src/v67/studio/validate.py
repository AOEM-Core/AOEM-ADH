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

import panels as lib
trial=dest
a=np.load(dest/'patch.npz')
Q=a['q'];out=a['fit']
T=np.vstack([Q[:,[0,1,2]],Q[:,[0,2,3]]])
def extend(mask):
    return np.r_[mask,np.ones(len(out)-len(v),bool)]
skin=extend((np.fromfile(app/'regions.bin','u1',offset=32)&1)>0)[T].all(1)
socket=np.isin(T,np.unique(f[socket])).all(1)&~skin
globe=np.isin(T,np.flatnonzero(g['eye_exteriors'])).all(1)
F=T
assert globe.any()
for side,rows in zip([-1,1],a['rows']):
    print('mean spacing',np.mean(np.linalg.norm(np.diff(out[rows[:,3:-3]],axis=0),axis=2),1))
print('seam drift',max(np.abs(out[r[2]]-v[r[2]]).max() for _,r,_ in rings))
lib.w,lib.h=1400,920
rate=6
with (trial/'exposure.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','phase','yaw','pitch','globe_pixels','blocked_only_by_socket'])
    for version in [67]:
        mesh=out
        for yaw,pitch in [(y,p) for y in (-75,-45,0,45,75) for p in (-20,0,20)]:
            R=matrix(yaw,pitch,0)
            for phase in [100]:
                a=mesh@R.T
                a[:,:2]=a[:,:2]*rate+[700,460]
                eye_depth=lib.depth(a,F[globe])
                exposed=eye_depth>lib.depth(a,F[skin])
                visible=exposed&(eye_depth>lib.depth(a,F[socket]))
                writer.writerow([version,phase,yaw,pitch,visible.sum(),exposed.sum()-visible.sum()])
                if phase==100 and visible.any():print(version,yaw,pitch,visible.sum())
