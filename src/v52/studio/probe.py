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
# Isolated endpoint design study, no change to blink evaluation.
def ease(t):
    t=np.clip(t,0,1)
    return t*t*(3-2*t)
def sculpt(v,peak):
    x,y,z=v.T
    u=np.abs(x)-np.where(x<0,1,0)
    outer=np.zeros(len(v),bool)
    outer[np.unique(F[skin])]=True
    outer[np.unique(F[socket|globe])]=False
    for side,r,_ in strips(root):
        outer[r[:2]]=False
    target=peak-.011*(y+5)**2-.025*(u-42)**2
    lift=np.maximum(target-z,0)
    weight=ease((u-24)/13)*ease((69-u)/16)*ease((y+36)/14)*ease((23-y)/15)*ease((z+6)/10)
    res=v.copy()
    res[:,2]+=outer*weight*lift**2/(lift+.25)
    assert np.array_equal(res[F[globe|socket]],v[F[globe|socket]])
    return res
t=sculpt(v,18.25)
np.savez(trial/'shape.npz',before=v,after=t,f=F,q=Q,mm=mm)
def front(p,y):
    a,b=p.transpose(1,0,2)
    keep=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[keep],b[keep]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))
image=Image.new('RGB',(1180,889),bg)
d=ImageDraw.Draw(image)
label(d,25,15,'闭眼侧面   /   固定眼球与内壁，只试外形',28)
label(d,786,23,'V14.52    ·    静态试验，未验收',20,muted)
with (trial/'chord.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','x','offset_mm','contact_span_mm'])
    for col,a in enumerate((v,t)):
        left=25+575*col
        label(d,left,69,['51　原始内折','52　外凸试形'][col],23,blue)
        p=view(a)
        p[:,:2]=(p[:,:2]-[218,139])*1.3+[276,155]
        image.paste(render(p,0,553,328,9.1*c[2],False)[0],(left,111))
        for side,r,_ in strips(root):
            for j in range(5,14):
                x=a[r[2,j],0]+.0001
                seg=cross(a,F[skin],x)
                delta=(front(seg,-8)-(front(seg,-18)+front(seg,2))/2)*mm
                writer.writerow([51+col,x,delta,np.linalg.norm(a[r[1,j]]-a[r[2,j]])*mm])
        d.rectangle((left,456,left+553,795),panel)
        def xy(b):
            return (left+300-b[2]*11,595-b[1]*11)
        for mask0,color in [(globe,'#65baff'),(socket,'#b3bdca'),(skin,'#28ce7e' if col else '#fa616b')]:
            seg=cross(a,F[mask0],44.01)
            for b,e in seg:
                if max(abs(b[1]),abs(e[1]))<18 and min(b[2],e[2])>-21 and max(b[1],e[1])<12:
                    d.line([xy(b),xy(e)],color,3)
        top,mid,low=[front(seg,y) for y in (2,-8,-18)]
        d.line([xy([0,2,top]),xy([0,-18,low])],'#ffe198',2)
        delta=(mid-(top+low)/2)*mm
        label(d,left+282,475,'中央附近纵切',19)
        label(d,left+282,510,'相对黄线  %+.2f mm'%delta,19)
        print('offset',delta)
label(d,25,809,'朝左为前方。红、绿均来自三角面切线，蓝色为眼球，灰色为内壁。',18)
label(d,25,845,'黄线连接同一切面上下两点。中点向前为正，单位为 GNM 模型毫米。',18,muted)
image.save(trial/'profile.png')
