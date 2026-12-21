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
study=np.load(dest.parent/'v65/profile.npz')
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
F=f
globe=g['eye_exteriors'][f].all(1)
out=np.load(dest/'profile.npz')['fit']
for a in [v,out]:
    err=[]
    for s,r,_ in rings:
        G=a[np.unique(eye)]
        G=G[G[:,0]*s>0]
        p=G[G[:,2]<0]
        C=np.linalg.lstsq(np.c_[p*2,np.ones(len(p))],(p*p).sum(1),rcond=None)[0][:3]
        for h in range(38,51,2):
            seg=cut(a,s*h,f[skin])
            for b in range(-12,13):
                err.append(np.linalg.norm([s*h-C[0],b-C[1],depth(seg,b)-C[2]])-(G[:,2].max()-C[2]+2.45))
    print('cap RMS u',np.sqrt(np.mean(np.square(err))), 'peak',np.max(np.abs(err)))
lib.w,lib.h=1400,920
rate=6
with (trial/'exposure.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','phase','yaw','pitch','globe_pixels','blocked_only_by_socket'])
    for version in [65,66]:
        mesh=v if version==65 else out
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
