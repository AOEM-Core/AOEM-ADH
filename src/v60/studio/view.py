from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
prev=np.load(trial.parent/'v59/study.npz')
seq=prev['after']
rings=list(strips(root))
def front(seg,y):
    a,b=seg.transpose(1,0,2)
    take=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[take],b[take]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))

result=np.load(trial/'study.npz')['after']
rows=list(csv.DictReader((trial.parent/'v50/camera.csv').open()))
image=Image.new('RGB',(1470,1100),bg)
d=ImageDraw.Draw(image)
label(d,20,12,'眉弓到面颊　/　眼球和睑缘一同前移，鼻根后收',26)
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
        label(pen,5,0,['59　侧面','60　侧面','60　斜面','60　正面'][k]+f' {i}%',15)
        image.paste(im,(14+486*j,60+259*k))
image.save(trial/'wide.png')


im=Image.new('RGB',(1380,844),bg)
d=ImageDraw.Draw(im)
label(d,20,12,'闭眼侧切　/　沿鼻侧、眼球中央、颞侧取样',26)
label(d,705,19,'蓝　眼球　　 灰　内壁　　 米色　59　　 青色　60',18,muted)
for col,x in enumerate([38.01,44.01,50.01]):
    l=16+455*col
    label(d,l,70,['靠鼻侧','眼球中央附近','靠外侧'][col]+f'    x = {x:.2f}',20,blue)
    img=Image.new('RGB',(438,416),panel)
    pen=ImageDraw.Draw(img)
    def pos(b):return 340-b[2]*14,115-b[1]*14
    for a,gp,c in [(seq,globe,'#6ab3ff'),(seq,socket,'#a2b4c7'),(seq,skin,'#f2c892'),(result,skin,'#55e5d3')]:
        for u1,u2 in cross(a[-1],F[gp],x):pen.line([pos(u1),pos(u2)],c,3)
    im.paste(img,(l,110))
for j,(tag,a) in enumerate([(59,seq),(60,result)]):
    k=4.4
    p=a[-1]*[k,-k,1]+[333,112,0]
    img,_=render(p,0,664,240,k,False)
    im.paste(img,(16+681*j,585))
    label(d,16+681*j,543,f'V14.{tag}    正面白模',20,blue)
im.save(trial/'comparison.png')
