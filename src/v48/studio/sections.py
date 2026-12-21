"""Cut evaluated triangles; no fitted outlines. Output distances in packed mesh units."""
import sys,json,csv
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont
root,mapping,source,out,font=map(Path,sys.argv[1:6])
out.mkdir(exist_ok=True)
g0=np.load(source)
g=dict(zip(g0['vertex_group_names'],g0['vertex_groups'][:,np.load(mapping)]>.5))
mask=np.fromfile(root/'regions.bin','u1',offset=32)
chart=json.loads((root/'socket.json').read_text())['chart']
raw=(root/'YA14.bin').read_bytes()
n,m=np.frombuffer(raw,'<i4',2)
Q=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
F=Q[:,[0,1,2,0,2,3]].reshape(-1,3)
skin=((mask[F]&1)>0).all(1)
socket=g['eye_sockets'][F].any(1)&~g['eyes'][F].any(1)&~skin
globe=g['eye_exteriors'][F].all(1)
frames=np.fromfile(root/'dense.raw','<f4').reshape(3,101,n,3)[0,::25].astype(float)
def key(i,j):return tuple(sorted((i,j)))
def cut(v,x,limit=18):
    positive=v[:,0]>x
    points={};adj={}
    crossing=positive[F].any(1)&~positive[F].all(1)&(skin|socket|globe)
    for k in np.flatnonzero(crossing):
        t=F[k];edges=[]
        for i,j in zip(t,np.roll(t,1)):
            if positive[i]==positive[j]:continue
            e=key(i,j);edges.append(e)
            points[e]=v[i,1:]+(v[j,1:]-v[i,1:])*((x-v[i,0])/(v[j,0]-v[i,0]))
        a,b=edges
        for u,w in [(a,b),(b,a)]:adj.setdefault(u,[]).append((w,k))
    def follow(e,group,sign=0):
        path=[e];ids=[]
        for _ in range(500):
            opts=[(w,k) for w,k in adj[e] if (not ids and group[k]) or (ids and ids[-1]!=k)]
            if not opts:break
            e,k=opts[0];path.append(e);ids.append(k)
            if e==path[0] or sign*points[e][0]>=limit:break
        return np.array([points[a] for a in path]),path
    eye,_=follow(next(a for a,b in adj.items() if globe[b[0][1]]),globe)
    assert np.allclose(eye[0],eye[-1])
    rows,_,_,_,bands=chart[int(x<0)]
    def on(row):
        return [key(i,j) for i,j in zip(row,np.roll(row,-1)) if i>=0 and j>=0 and positive[i]!=positive[j]]
    ends=sorted(on(rows[0]),key=lambda a:-points[a][0])
    assert len(ends)==2,(x,ends)
    lids=[]
    for sign,e in zip((1,-1),ends):
        a,path=follow(e,skin,sign)
        b,_=follow(e,socket,sign)
        ii=[next(i for i,k in enumerate(path) if k in on(r)) for r in bands[:2]]
        lids.append((a,b,a[ii[0]:ii[1]+1]))
    return eye,lids
def trim(p,s,cap=16.5):
    stop=np.where(p[:,0]*s>=cap)[0][0]
    a,b=p[stop-1:stop+1]
    return np.vstack([p[:stop],a+(b-a)*(cap*s-a[0])/(b[0]-a[0])])
def distance(p,q):
    def proj(a,b):
        d=np.diff(b,axis=0)
        r=a[:,None]-b[:-1]
        t=np.clip((r*d).sum(2)/np.maximum(1e-20,(d*d).sum(1)),0,1)
        return np.linalg.norm(r-t[:,:,None]*d,axis=2).min()
    def split(a,b):
        d=np.diff(a,axis=0)
        r=b[None]-a[:-1,None]
        z=r[:,:,0]*d[:,None,1]-r[:,:,1]*d[:,None,0]
        return z[:,1:]*z[:,:-1]<0
    if (split(p,q)&split(q,p).T).any():raise ValueError('intersecting segments')
    return min(proj(p,q),proj(q,p))
def depth(p,y):
    a=p[:-1];b=p[1:]
    k=(a[:,0]>y)!=(b[:,0]>y)
    return (a[k,1]+(b[k,1]-a[k,1])*(y-a[k,0])/(b[k,0]-a[k,0])).max()
def measure(v,x):
    eye,lids=cut(v,x)
    lids=[(trim(a,s),trim(b,s),r) for s,(a,b,r) in zip([1,-1],lids)]
    bands=[];values=[];edges=[]
    for s,(a,b,r) in zip([1,-1],lids):
        y=a[0,0]+s*.65
        t=depth(a,y)-depth(b,y)
        assert t>0
        edge=np.vstack([a[::-1],b[1:]])
        gap=distance(edge,eye)
        assert gap>0
        values.extend([y,t,gap])
        bands.append(r);edges.append(edge)
    minimum=distance(*edges)
    separation=distance(*bands)
    assert minimum>0
    width=0.
    if separation<=.01:
        u,l=bands
        assert abs(u[:,0].mean()-l[:,0].mean())<.01 and np.allclose(u[[0,-1],1],l[[0,-1],1],atol=.0001)
        width=np.linalg.norm(np.diff(u,axis=0),axis=1).sum()
    # Positive separation and exterior membership imply disjoint sections.
    def penetration(p,q):
        a,b=q[:-1],q[1:]
        inside=[]
        for y,z in p:
            k=(a[:,0]>y)!=(b[:,0]>y)
            hits=a[k,1]+(b[k,1]-a[k,1])*(y-a[k,0])/(b[k,0]-a[k,0])
            if np.count_nonzero(hits>z)%2:inside.append(distance(np.array([[y,z],[y,z]]),q))
        return max(inside,default=0.)
    eye_pen=max(penetration(edge,eye) for edge in edges)
    lid_pen=max(penetration(edges[k],np.vstack([edges[1-k],edges[1-k][0]])) for k in range(2))
    assert eye_pen==lid_pen==0
    return eye,lids,values+[minimum,separation,width,eye_pen,lid_pen]
bg='#0e1724';panel='#192738';fg='#edf3fa';muted='#abc0d5';teal='#51ddc8';orange='#ffb570';blue='#64afff';gold='#ffe782'
def label(d,x,y,t,size=22,c=fg):
    d.text((x,y),t,font=ImageFont.truetype(str(font),size),fill=c)
def section(result,w=540,h=435,zoom=False):
    eye,lids,vals=result
    im=Image.new('RGB',(w,h),panel);d=ImageDraw.Draw(im)
    scale=min(h/38,w/47)
    cy,cz=(0,0)
    if zoom:
        cy,cz=lids[0][2][[0,-1]].mean(0)
        scale=w/8
    def xy(p):
        return [(round(w*.44-(z-cz)*scale),round(h*.5-(y-cy)*scale)) for y,z in p]
    d.polygon(xy(eye),'#213f5c')
    d.line(xy(eye),blue,3)
    for (a,b,r),c,fill in zip(lids,[teal,orange],['#206560','#955936']):
        d.polygon(xy(np.vstack([a[::-1],b])),fill)
        d.line(xy(a),c,3)
        d.line(xy(b),fg,2)
        if vals[8]>0:d.line(xy(r),gold,5)
    return im
def sheets():
    with (out/'measurements.csv').open('w',newline='') as file:
        table=csv.writer(file)
        table.writerow('blink_percent x upper_y upper_z_thickness upper_eye_gap lower_y lower_z_thickness lower_eye_gap min_lid_gap band_gap contact_span eye_penetration lid_penetration'.split())
        for side,name in [(1,'L'),(-1,'R')]:
            for i,v in enumerate(frames):
                board=Image.new('RGB',(1720,728),bg);d=ImageDraw.Draw(board)
                label(d,34,18,f'ADH   /   14.48     {name}      闭眼 {25*i}%    ·    矢状切片',32)
                for j,(title,c) in enumerate(zip(['上睑','下睑','眼球表面','睑内壁','接触带'],[teal,orange,blue,fg,gold])):
                    label(d,880+j*161,27,'━ '+title,21,c)
                for j,(x,title) in enumerate(zip([32.01,44.501227 if side==1 else 45.264246,63.01],['鼻侧','中央','颞侧'])):
                    x*=side;result=measure(v,x);t=result[2]
                    table.writerow([25*i,x,*np.round(t,7)])
                    left=32+j*562
                    label(d,left,82,f'0{j+1}   {title}     X = {x:.2f}',22,muted)
                    board.paste(section(result),(left,124))
                    label(d,left,578,f'厚度    {t[1]:.2f}  /  {t[4]:.2f}       球隙    {t[2]:.2f}  /  {t[5]:.2f}',21)
                    label(d,left,617,f'睑距    {t[6]:.6f}      接触宽度    {t[8]:.3f}',21,gold if t[8] else muted)
                label(d,32,679,'前方 ←      上 / 下睑   ·   模型单位   ·   切片上下缘为裁切边界   ·   黄色表示睑距 ≤ 0.01，线宽仅用于辨识',20,muted)
                board.save(out/f'{name}{25*i}.png')
def summary():
    im=Image.new('RGB',(1690,620),bg);d=ImageDraw.Draw(im)
    label(d,26,16,'14.48    /    左眼中央矢状切片      ·      前方 ←',28)
    for i,(title,c) in enumerate(zip(['上睑','下睑','球面','内壁','接触带'],[teal,orange,blue,fg,gold])):
        label(d,890+i*150,22,'━ '+title,20,c)
    for i,v in enumerate(frames):
        x=20+i*332
        res=measure(v,44.501227)
        label(d,x,78,f'{i*25}% ',26)
        im.paste(section(res,320,396),(x,128))
        label(d,x,542,f'睑距   {res[2][6]:.6f}',19,muted)
        label(d,x,577,f'厚度   {res[2][1]:.2f}  /  {res[2][4]:.2f}',19,muted)
    im.save(out/'summary.png')
    im=Image.new('RGB',(1690,596),bg);d=ImageDraw.Draw(im)
    label(d,25,16,'14.48    /    左眼闭合接触面放大      ·      前方 ←',28)
    for j,(x,title) in enumerate(zip([32.01,44.501227,63.01],['鼻侧','中央','颞侧'])):
        result=measure(frames[-1],x)
        left=18+558*j
        label(d,left,76,title+'     X = '+str(round(x,3)),22,muted)
        im.paste(section(result,540,395,True),(left,117))
        label(d,left,535,f'接触带 {result[2][8]:.3f}     最小睑距 {result[2][6]:.7f}',22,gold)
    im.save(out/'contact.png')
if __name__=='__main__':
    sheets()
    summary()
