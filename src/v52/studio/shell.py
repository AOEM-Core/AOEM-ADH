from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
study=np.load(trial.parent/'v51/evaluated.npz')
rows=list(csv.DictReader((trial.parent/'v50/camera.csv').open()))
r=next(t for t in rows if t['view']=='01_02' and float(t['mm'])==2000)
c=np.array([float(r[k]) for k in ('cx','cy','scale','yaw','pitch','roll')])
v=study['native'][0,100].astype(float)
def view(v):
    p=camera(v,c,mm/2000)
    p[:,:2]=(p[:,:2]-[155,162])*7+[218,139]
    return p
seq=study['native'][0].astype(float)
eye=seq[0,np.unique(F[globe])]
C=center(eye[(eye[:,0]>0)&(eye[:,2]<3)])
_,ring,_=next(strips(root))
xs=C[0]+np.linspace(-10,10,41)
layers=np.linspace(0,1,49)
def polar(b):
    y,z=(b-C)[...,1:].T
    return np.arctan2(y,z)
def rim(a,sign):
    b=a[ring[1,sign*np.arange(3,16)]][::-1]
    assert np.all(np.diff(b[:,0])>0)
    return np.interp(xs,b[:,0],polar(b))
def shell(theta,sign,thick):
    rows=[]
    for x,end in zip(xs,theta):
        cut=cross(seq[0],F[globe],x)
        ang=end+(sign*1.15-end)*layers
        ray=np.stack((np.sin(ang),np.cos(ang)),1)
        normal=ray[:,::-1]*[1,-1]
        a,b=(cut-C)[:,:,1:].transpose(1,0,2)
        s,t=normal@a.T,normal@b.T
        u=s/np.where(abs(s-t)>1e-12,s-t,np.nan)
        dist=np.where((u>=0)&(u<=1),ray@a.T+u*(ray@(b-a).T),-np.inf).max(1)
        assert np.isfinite(dist).all() and dist.min()>0
        # Separate uncalibrated clearance and thickness controls in model units.
        p=np.empty((2,len(ray),3));p[:,:,0]=x
        for j in (0,1):p[j,:,1:]=C[1:]+ray*(dist[:,None]+.35+j*thick)
        rows.append(p)
    return np.array(rows)
grid=np.arange(len(xs)*2*len(layers)).reshape(len(xs),2,-1)
def faces(a):
    return np.stack([a[:-1,:-1],a[1:,:-1],a[1:,1:],a[:-1,1:]],-1).reshape(-1,4)
q=np.concatenate([faces(grid[:,0]),faces(grid[:,1])[:,::-1],faces(grid[:,:,0])[:,::-1],faces(grid[:,:,-1]),faces(grid[0])[...,::-1],faces(grid[-1])])
tri=q[:,[0,1,2,0,2,3]].reshape(-1,3)
image=Image.new('RGB',(1500,600),bg)
d=ImageDraw.Draw(image)
label(d,18,10,'上睑包裹试验　/　实际眼球网格 ＋ 独立双层睑壳',27)
label(d,20,57,'青色上睑　橙色下睑　蓝色眼球　·　取原生睑缘方向，厚度与间隙为试验参数，尚未连接面部',19,muted)
states=[]
for j,i in enumerate([0,25,50,75,100]):
    pair=[]
    for sign,thick in [(1,4.2),(-1,3.6)]:
        a=shell(rim(seq[i],sign),sign,thick)
        pair.append(a.reshape(-1,3))
    states.append(pair)
    if j%2:continue
    x0=15+490*(j//2)
    label(d,x0,106,str(i)+'%',21)
    def xy(b):return x0+247-(b[2]-C[2])*7.6,360-(b[1]-C[1])*7.6
    for b,h in cross(seq[0],F[globe],C[0]+.01):d.line([xy(b),xy(h)],'#66b8ff',3)
    for a,color in zip(pair,['#46d7b8','#ffa559']):
        seg=cross(a,tri,C[0]+.01)
        for b,h in seg:d.line([xy(b),xy(h)],color,3)
image.save(trial/'shell.png')
np.savez(trial/'shell.npz',states=states,q=q,eye=seq[0],faces=F[globe],mm=mm)
