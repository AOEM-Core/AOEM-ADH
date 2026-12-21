from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
prev=np.load(trial.parent/'v58/study.npz')
seq=prev['after']
rings=list(strips(root))

rows=list(csv.DictReader((trial.parent/'v50/camera.csv').open()))
def cam(key):
    row=next(rr for rr in rows if rr['view']==key and float(rr['mm'])==2000)
    return np.array([float(row[z]) for z in ('cx','cy','scale','yaw','pitch','roll')])
def project_gap(a,cc):
    s=-np.sign(cc[3])
    p=camera(a,cc,mm/2000)
    group=np.unique(F[globe])
    group=group[s*a[group,0]>0]
    apex=p[group[np.argmin(s*p[group,0])]]
    line=cross(p[:,[1,2,0]],F[skin],apex[1])
    return s*apex[0]-(s*line[:,:,2]).min(),apex
from scipy.sparse import coo_matrix,vstack
from scipy.optimize import minimize
from scipy.interpolate import PchipInterpolator
def ease(x):
    x=np.clip(x,0,1)
    return x*x*(3-2*x)

def measure(a,cc):
    p=camera(a,cc,mm/2000)
    s=-np.sign(cc[3])
    eye=np.unique(F[globe])
    eye=eye[s*a[eye,0]>0]
    tip=p[eye[np.argmin(s*p[eye,0])]]
    fil=skin&(abs(a[F,0])<18).all(1)
    line=cross(p[:,[1,2,0]],F[fil],tip[1])
    return s*tip[0]-(s*line[:,:,2]).min()

def front(seg,y):
    a,b=seg.transpose(1,0,2)
    take=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[take],b[take]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))
data=np.load(trial/'study.npz')
result=data['after']
lift,bridge=data['lift'],data['bridge']
with (trial/'angles.csv').open('w',newline='') as fp:
    wri=csv.writer(fp)
    wri.writerow(['view','yaw','eye_mm','bridge_mm','gap_px','apex_x','apex_y'])
    for key in ['07_04','07_06','02_04','02_06']:
        for move,back in [(0,0),(.5,0),(1,0),(1.5,0),(2,0),(0,1.2),(2,1.2)]:
            a=seq[0].copy()
            a[:,2]+=(lift*move-bridge*back)/mm
            for da in [0,-5,5]:
                cc=cam(key)
                cc[3]+=da
                wri.writerow([key,cc[3],move,back,measure(a,cc),*project_gap(a,cc)[1][:2]])
with (trial/'depth.csv').open('w',newline='') as fp:
    wt=csv.writer(fp)
    wt.writerow(['version','side','bridge_minus_eye_mm','vertical_mm','transverse_mm'])
    for version,a in [(58,seq),(59,result)]:
        for s in [1,-1]:
            group=np.unique(F[globe])
            group=group[s*a[0,group,0]>0]
            x,y,z=a[0,group[a[0,group,2].argmax()]]
            def sag(b,x,y,r):
                line=cross(b,F[skin],x)
                return (front(line,y)-.5*(front(line,y-r)+front(line,y+r)))*mm
            wt.writerow([version,s,(front(cross(a[0],F[skin],.001),y)-z)*mm,sag(a[-1],x,y,8),sag(a[-1][:,[1,0,2]],y,x,12)])
board=Image.new('RGB',(1450,920),bg)
d=ImageDraw.Draw(board)
label(d,18,12,'眼球前缘与鼻根　/　同一机位对照',28)
label(d,720,20,'蓝色为实际眼表　·　虚线经过近眼投影最前端',18,muted)
for j,(cc,title) in enumerate([(cam('07_04'),'V09B 左向拟合'),(cam('07_06'),'V09B 右向拟合'),(np.array([0.,0.,1.,-90.,0.,0.]),'正侧正交')]):
    label(d,18+478*j,65,title+f'   {cc[3]:.1f}°',20,blue)
    for i,(a,name) in enumerate([(seq[0],'58'),(result[0],'59'),(result[0],'59 透显')]):
        s=-np.sign(cc[3])
        p=camera(a,cc,mm/2000 if j!=2 else 0)
        group=np.unique(F[globe])
        group=group[s*a[group,0]>0]
        tip=p[group[np.argmin(s*p[group,0])]].copy()
        mag=3.7
        p[:,:2]=(p[:,:2]-cc[:2])*mag+[219 if s==1 else 246,108]
        im,_=render(p,s,464,254,mag*cc[2],i==2)
        pen=ImageDraw.Draw(im)
        tx=(tip[0]-cc[0])*mag+ (219 if s==1 else 246)
        for h in range(0,254,11):pen.line((tx,h,tx,h+5),'#137779',2)
        pen.rectangle((0,0,94,28),panel)
        label(pen,6,2,name,16)
        board.paste(im,(15+478*j,100+266*i))
board.save(trial/'position.png')

# Compare the visible near eye only, at annotated rows. Opaque untextured pass.
with (trial/'visible.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['view','version','count','ref_x','visible_x','mae_px'])
    for key in ['07_04','07_06','02_04','02_06']:
        cc=cam(key)
        s=-np.sign(cc[3])
        ref=np.asarray(profile_data[key]['eye'])
        for ver,a in [(58,seq[0]),(59,result[0])]:
            p=camera(a,cc,mm/2000)
            lib.w,lib.h=672,224
            x0=round(ref[:,0].mean())-42
            y0=int(ref[:,1].min())-10
            p[:,:2]=(p[:,:2]-[x0,y0])*8
            eye=lib.depth(p,F[globe&(s*a[F,0]>0).all(1)])
            vis=eye>lib.depth(p,F[skin|socket])
            vals=[]
            for xx,yy in ref:
                ix=np.where(vis[round((yy-y0)*8)])[0]
                if len(ix):vals.append([xx,x0+s*(s*ix).min()/8])
            vals=np.asarray(vals)
            assert len(vals)
            writer.writerow([key,ver,len(vals),*vals.mean(0),np.mean(abs(vals[:,0]-vals[:,1]))])
