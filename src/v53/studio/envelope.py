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
def ease(x):
    x=np.clip(x,0,1)
    return x*x*(3-2*x)
rings=list(strips(root))
outer=np.zeros(len(v),bool)
outer[F[skin]]=True
outer[F[globe|socket]]=False
for side,r,_ in rings:outer[r[:3]]=False
# Enforce an oriented area floor on moved triangles. Depth-only changes
# make each signed area projection affine in vertex displacement.
faces=F[outer[F].any(1)]
def limit(a,d):
    m=faces[np.any(d[faces]>0,axis=1)]
    if not len(m):return d
    p=a[m]
    n=np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0])
    e=np.roll(p,1,axis=1)-np.roll(p,-1,axis=1)
    grad=(e[:,:,1]*n[:,None,0]-e[:,:,0]*n[:,None,1])
    grad*=outer[m]&(d[m]>0)
    bound=-.72*(n*n).sum(1)
    for _ in range(32):
        deficit=bound-(grad*d[m]).sum(1)
        bad=np.flatnonzero(deficit>1e-9)
        if not len(bad):break
        for i in bad:
            g=grad[i]
            d[m[i]]+=g*deficit[i]/(g@g)
    return d
from scipy.sparse import coo_matrix
edges=np.column_stack((Q.ravel(),np.roll(Q,1,axis=1).ravel()))
edges=edges[outer[edges].all(1)]
adj=coo_matrix((np.ones(len(edges)),edges.T),shape=(n,n)).tocsr()
adj=adj+adj.T
count=np.maximum(1,adj.sum(1).A1)
def deform(a,blink):
    x,y,z=a.T
    u=abs(x)-(x<0)
    target=17.5-.012*(y+4)**2-.021*(u-43)**2
    lift=np.maximum(target-z,0)
    weight=ease((u-31)/10)*ease((64-u)/13)*ease((y+38)/20)*ease((28-y)/17)*ease((z+6)/9)
    delta=outer*weight*lift**2/(lift+.3)
    # Rounded support extends beyond the moving margin.
    strength=.38+.62*ease(blink)
    delta*=strength
    free=(weight>0)&outer
    original=delta.copy()
    for _ in range(8):
        delta=np.where(free,.2*original+.8*(adj@delta/count),0)
    for side,r,_ in rings:
        delta[r[3,r[3]>=0]]*=.89
    t=a.copy()
    t[:,2]+=limit(a,delta)
    assert np.array_equal(a[~outer],t[~outer])
    return t
from scipy.sparse.csgraph import dijkstra
# Bound depth gradients along edges by propagating upper bounds from every vertex.
i0,j0=np.column_stack((Q.ravel(),np.roll(Q,1,axis=1).ravel())).T
active=outer[i0]|outer[j0]
i0,j0=np.unique(np.sort(np.array([i0[active],j0[active]]).T,axis=1),axis=0).T
seeds=np.unique(np.r_[i0,j0])
def cap(a,d):
    gap=a[i0]-a[j0]
    reach=np.sqrt(2.2**2*(gap*gap).sum(1)-(gap[:,:2]**2).sum(1))
    graph=coo_matrix((np.r_[reach+gap[:,2],reach-gap[:,2],d[seeds]],
        (np.r_[i0,j0,np.full_like(seeds,n)],np.r_[j0,i0,seeds])),shape=(n+1,n+1)).tocsr()
    return np.minimum(d,dijkstra(graph,indices=n)[:-1])

seq=study['native'][0].astype(float)
result=np.array([deform(a,i/100) for i,a in enumerate(seq)])
limited=np.array([a+np.outer(limit(a,cap(a,np.maximum(0,(t-a)[:,2]))),[0,0,1]) for a,t in zip(seq,result)])
np.savez(trial/'study.npz',before=seq,after=result,limited=limited,f=F,q=Q,mm=mm)
t=result[-1]
def front(p,y):
    a,b=p.transpose(1,0,2)
    keep=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[keep],b[keep]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))
image=Image.new('RGB',(1180,889),bg)
d=ImageDraw.Draw(image)
label(d,25,15,'闭眼侧面   /   固定眼球与内壁，只试外形',28)
label(d,786,23,'V14.53    ·    闭眼试验，未验收',20,muted)
with (trial/'chord.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','x','offset_mm','contact_span_mm'])
    for col,a in enumerate((v,t)):
        left=25+575*col
        label(d,left,69,['51　原始内折','53　外凸试形'][col],23,blue)
        p=view(a)
        p[:,:2]=(p[:,:2]-[218,139])*1.3+[276,155]
        image.paste(render(p,0,553,328,9.1*c[2],False)[0],(left,111))
        for side,r,_ in strips(root):
            for j in range(5,14):
                x=a[r[2,j],0]+.0001
                seg=cross(a,F[skin],x)
                delta=(front(seg,-8)-(front(seg,-18)+front(seg,2))/2)*mm
                writer.writerow([51+2*col,x,delta,np.linalg.norm(a[r[1,j]]-a[r[2,j]])*mm])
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
image=Image.new('RGB',(1470,1100),bg)
d=ImageDraw.Draw(image)
label(d,20,12,'眉弓到面颊　/　固定眼球，检查睑面连续性',26)
for j,i in enumerate([0,50,100]):
    for k,(a,key) in enumerate([(seq[i],'02_04'),(result[i],'02_04'),(result[i],'02_01'),(result[i],'02_02')]):
        row=next(rr for rr in rows if rr['view']==key and float(rr['mm'])==2000)
        cc=np.array([float(row[z]) for z in ('cx','cy','scale','yaw','pitch','roll')])
        p=camera(a,cc,mm/2000)
        mag=[3.7,3.7,3.6,2.5][k]
        p[:,:2]=(p[:,:2]-[[163,229],[163,229],[228,238],[265,240]][k])*mag+[241,125]
        im,_=render(p,0,476,246,mag*cc[2],False)
        pen=ImageDraw.Draw(im)
        pen.rectangle((0,0,132,27),panel)
        label(pen,5,0,['51　侧面','53　侧面','53　斜面','53　正面'][k]+f' {i}%',15)
        image.paste(im,(14+486*j,60+257*k))
image.save(trial/'wide.png')
