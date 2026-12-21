from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
prev=np.load(trial.parent/'v55/study.npz')
seq=prev['after']
rings=list(strips(root))
windows={'04_02':[(194,240,258,272),(295,341,258,272)],'09_06':[(115,212,319,342),(328,425,319,342)]}
from scipy.ndimage import gaussian_filter
def trace(key,side):
    gray=np.asarray(Image.open(next(refs.glob('*/'+key+'_*.png'))).convert('L'),float)
    l,r,y,b=windows[key][int(side>0)]
    crop=gaussian_filter(gray[y:b,l:r+1],(.7,1.1))
    idx=np.argmin(crop,axis=0)
    assert idx.min()>0 and idx.max()<len(crop)-1
    a,m,c=crop[idx[None,:]+np.arange(-1,2)[:,None],np.arange(len(idx))]
    sub=idx+.5*(a-c)/(a+c-2*m)
    return sub[::side]/(r-l)
def model(a,side,r):
    p=a[r[2,15:0:-1]]
    return side*p[:,0],-p[:,1]
u=np.linspace(0,1,101)
def chord(t):
    return t-np.linspace(t[0],t[-1],len(t))
def refcurve(key,side):
    t=trace(key,side)
    return chord(np.interp(u,np.linspace(0,1,len(t)),t))
def arc(a,side,r):
    x,y=model(a,side,r)
    assert np.all(np.diff(x)>0)
    return chord(np.interp(u,(x-x[0])/(x[-1]-x[0]),y))/(x[-1]-x[0])
result=np.load(trial/'study.npz')['after']
mid=np.load(trial.parent/'v56/study.npz')['after']
np.testing.assert_array_equal(result[:,:,:2],mid[:,:,:2])
with (trial/'metrics.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','side','peak_percent','fit_mae_percent','check_mae_percent','slope_percent'])
    for version,a in [(55,seq[-1]),(57,result[-1])]:
        for s,r,_ in rings:
            x,y=model(a,s,r)
            t=arc(a,s,r)
            writer.writerow([version,s,100*t.max(),*[100*abs(t-refcurve(key,s)).mean() for key in windows],100*(y[-1]-y[0])/(x[-1]-x[0])])
for side,r,_ in rings:
    j=np.r_[1:16,-15:0]
    for row in (1,2):
        np.testing.assert_allclose((seq-result)[-1,r[row,1:16]],(seq-result)[-1,r[row,-np.arange(1,16)]],atol=1e-7)
    print('span max',np.max(np.linalg.norm(result[:,r[1,j]]-result[:,r[2,j]],axis=2))*mm)
np.savez(trial/'indices.npz',eye=F[globe],back=np.concatenate([r[1,1:16] for _,r,_ in rings]),liner=np.unique(F[socket]))
rows=list(csv.DictReader((trial.parent/'v50/camera.csv').open()))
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
        label(pen,5,0,['55　侧面','57　侧面','57　斜面','57　正面'][k]+f' {i}%',15)
        image.paste(im,(14+486*j,60+257*k))
image.save(trial/'wide.png')

image=Image.new('RGB',(1260,734),bg)
d=ImageDraw.Draw(image)
label(d,24,12,'芽　/　闭眼弧线与正面白模',28)
styles=[('04_02','#f6bf72'),('09_06','#dda2ef'),('55','#ff8888'),('57','#79caff')]
for i,(name,color) in enumerate(styles):
    label(d,530+i*175,18,('V09B ' if i<2 else 'V14.')+name,18,color)
for j,(s,r,_) in enumerate(rings[::-1]):
    x0=25+j*620
    label(d,x0,78,'画面'+('左' if s<0 else '右')+'眼　　内眦 → 外眦',19)
    for y in (0,5,10):
        yy=125+y*11
        d.line((x0+50,yy,x0+570,yy),'#374965',1)
        label(d,x0,yy-12,str(y)+'%',15,muted)
    for name,color in styles:
        vals=refcurve(name,s) if name in windows else arc((seq if name=='55' else result)[-1],s,r)
        d.line(list(zip(x0+50+u*520,125+vals*1100)),color,3)
    a=[seq,result][j][-1]
    p=a*[3.8,-3.8,1]+[300,142,0]
    im,_=render(p,0,600,320,3.8,False)
    image.paste(im,(x0,326))
    label(d,x0,289,['V14.55','V14.57'][j]+'　正交正面',19,blue)
label(d,22,665,'图中弧高以眼宽为单位，纵向放大约两倍。两端对齐后比较形状，未比较眼角绝对位置。',18,muted)
label(d,22,698,'参考取睫毛根部暗线，模型取睑缘前排。两者存在偏差，曲线仅作辅助。',18,muted)
image.save(trial/'front.png')

def front(seg,y):
    a,b=seg.transpose(1,0,2)
    take=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[take],b[take]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))
canvas=Image.new('RGB',(1480,904),bg)
d=ImageDraw.Draw(canvas)
label(d,24,16,'睑缘与眼表　/　全闭同机位复核',29)
label(d,805,25,'蓝色眼表　·　灰色内层　·　浅色皮肤与睑缘',19,muted)
cc=next(r for r in rows if r['view']=='02_04' and float(r['mm'])==2000)
cc=np.array([float(cc[k]) for k in ('cx','cy','scale','yaw','pitch','roll')])
with (trial/'cuts.csv').open('w',newline='') as fh:
    writer=csv.writer(fh)
    writer.writerow(['version','x','y','chord_mm'])
    for col,(version,a) in enumerate([(55,seq[-1]),(56,mid[-1]),(57,result[-1])]):
        left=17+485*col
        label(d,left,76,['55　原始闭合线','56　下移睑缘','57　沿眼表调整'][col],22,blue)
        p=camera(a,cc,mm/2000)
        p[:,:2]=(p[:,:2]-[163,229])*4.3+[235,140]
        canvas.paste(render(p,0,470,285,4.3*cc[2],False)[0],(left,119))
        im=Image.new('RGB',(470,374),panel)
        e=ImageDraw.Draw(im)
        def xy(b):return 250-b[2]*10,143-b[1]*10
        for group,color in [(globe,'#63afff'),(socket,'#99adc4'),(skin,'#f9e1b4')]:
            seg=cross(a,F[group],44.01)
            for b,h in seg:e.line([xy(b),xy(h)],color,3)
        canvas.paste(im,(left,416))
        for x in [44.01,38.01,50.01,-45.01,-39.01,-51.01]:
            line=cross(a,F[skin],x)
            for y in [-8,-10,-11]:
                delta=(front(line,y)-.5*(front(line,y-10)+front(line,y+10)))*mm
                writer.writerow([version,x,y,delta])
                if x==44.01:print(version,y,round(delta,3))
label(d,22,808,'下排为同一纵切面。鼻尖朝左，切面穿过眼球中央附近。',20)
label(d,22,851,'睑缘后排间距取网格点到最近眼球三角面的距离，不能据此认定组织厚度。',18,muted)
canvas.save(trial/'comparison.png')
