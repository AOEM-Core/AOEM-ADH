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
canvas=Image.new('RGB',(1536,1200),bg)
d=ImageDraw.Draw(canvas)
label(d,22,13,'芽　/　同一眼球，三个闭眼阶段',30)
label(d,826,23,'V14.51 原生网格　·　V14.52 复核　·　鼻尖朝左',21,muted)
seq=study['native'][0].astype(float)
eye=np.unique(F[globe])
assert np.allclose(seq[[0,50,100]][:,eye],seq[0,eye],atol=.0001)
eye0=seq[0,eye];eye0=eye0[eye0[:,0]>0]
C=center(eye0[eye0[:,2]<3])
print(C)
for col,i in enumerate([0,50,100]):
    a=seq[i]
    x0=14+508*col
    k=1.22
    tip=seq[0,seq[0,:,2].argmax()]
    pos=(a-tip)*[-k,-k,k]+[0,299,0]
    pos[:,0]=37-(a[:,2]-tip[2])*k
    pos[:,2]=a[:,0]
    im,_=render(pos,1,498,452,k,True)
    e=ImageDraw.Draw(im)
    label(e,12,10,['睁眼　0%','半闭　50%','闭眼　100%'][col],20)
    cx,cy=37-(C[2]-tip[2])*k,299-(C[1]-tip[1])*k
    for u in range(-44,45,8):
        e.line((cx+u,cy,cx+u+4,cy),gold,1)
        e.line((cx,cy+u,cx,cy+u+4),gold,1)
    _,ring,_=next(strips(root))
    for sign,color in [(1,'#13b49d'),(-1,'#ff9c42')]:
        edge=pos[ring[2,sign*np.arange(5,20)],:2]
        e.line(list(map(tuple,edge)),color,2)
    canvas.paste(im,(x0,70))
    p=view(a)
    p[:,:2]=(p[:,:2]-[218,139])*1.1+[249,122]
    canvas.paste(render(p,0,498,255,7.7*c[2],False)[0],(x0,532))
    im=Image.new('RGB',(498,316),panel)
    e=ImageDraw.Draw(im)
    def xy(b):return 250-(b[2]-C[2])*5.6,158-(b[1]-C[1])*5.6
    for mask0,color in [(globe,'#65baff'),(socket,'#c4d0e0'),(skin,'#fb8080')]:
        for b,h in cross(a,F[mask0],C[0]):
            e.line([xy(b),xy(h)],color,3)
    u,z=xy(C)
    e.line((u-9,z,u+9,z),gold,2);e.line((u,z-9,u,z+9),gold,2)
    canvas.paste(im,(x0,797))
label(d,18,1124,'上排　正侧透视，青橙为睑缘投影　　　中排　封图机位不透明白模　　　下排　经拟合球心的网格纵切',19)
label(d,18,1158,'红线为现有皮肤与睑缘，蓝线为眼表，灰线为眼窝内层。闭合处仍向内折。',19,muted)
canvas.save(trial/'triptych.png')
# Local references remain in place.
import os
html=['''<!doctype html><meta charset="UTF-8"><title>52 · 眼睑复核</title>
<style>body{background:#101923;color:#e1eaf7;font:17px/1.7 "Microsoft YaHei";max-width:1510px;margin:auto;padding:25px}section{display:grid;grid-template-columns:repeat(3,1fr);gap:14px}img{width:100%}h2{color:#89bbff}article{background:#192738;padding:12px}p{max-width:960px}</style>
<h1>芽　/　眼球支撑与闭眼轮廓</h1>
<p>上排取自 V09B。下排用各自的参考机位投影 51 睁眼网格。比较眉弓至睑缘的过渡、眼裂开度和下睑到面颊的连续性。图像拟合有残差。</p><section>''']
keys=['02_04','02_01','02_02','04_02','09_06']
def reference(key):
    path=next(refs.glob('*/'+key+'_*.png'))
    return '<article>'+key+'　V09B<img src="'+path.resolve().as_uri()+'"></article>'
html.extend(map(reference,keys[:3]))
for key in keys[:3]:
    r=next(t for t in rows if t['view']==key and float(t['mm'])==2000)
    cam=np.array([float(r[k]) for k in ('cx','cy','scale','yaw','pitch','roll')])
    p=camera(seq[0],cam,mm/2000)
    render(p,0,504,504,cam[2],False)[0].save(trial/(key+'.png'))
    html.append('<article>'+key+'　51 白模<img src="'+key+'.png"></article>')
html.append('</section><h2>闭眼　/　观察上睑饱满度、闭合线与眼角</h2><section>')
html.extend(map(reference,keys[3:]))
p=camera(seq[-1],cam,mm/2000)
render(p,0,504,504,cam[2],False)[0].save(trial/'closed.png')
html.append('<article>51　正面，未与闭眼参考配准<img src="closed.png"></article></section><h2>侧位与真实切片</h2><img src="triptych.png"><h2>失败对照　/　仅改外皮会拉宽接触面，连内壁移动会脱离眼表</h2><img src="profile.png"><img src="profileC.png">')
(trial/'review.html').write_text(''.join(html),encoding='utf8')
with (trial/'motion.csv').open('w',newline='') as fp:
    w=csv.writer(fp)
    w.writerow(['side','region','count','phase','median_travel_mm','p90_mm','median_up_mm','median_forward_mm'])
    for side,ring,_ in strips(root):
        name='left' if side==1 else 'right'
        bands={'upper_edge':ring[2,5:14],'lower_edge':ring[2,-np.arange(5,14)]}
        for key in ['orbital','infraorbital','brow']:
            sel=g[name+'_'+key+'_region'].copy()
            sel[ring[ring>=0]]=False
            ix=np.intersect1d(np.flatnonzero(sel),np.unique(F[skin]))
            bands[key]=ix
        for key,ix in bands.items():
            if not len(ix):continue
            for phase in (25,50,75,100):
                delta=(seq[phase,ix]-seq[0,ix])*mm
                row=[name,key,len(ix),phase,*np.percentile(np.linalg.norm(delta,axis=1),[50,90]),*np.median(delta[:,1:],0)]
                w.writerow(row)
                if phase==100:print(*row)
