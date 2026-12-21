"""Frozen view mesh comparison."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
from perspective import camera
trial=Path(sys.argv[9])
study=np.load(trial/'sweep.npz')
weights=study['weight']
rows=list(csv.DictReader((trial/'camera.csv').open()))
assert not any(r['affected']=='True' for r in csv.DictReader((trial/'zones.csv').open()))
assert all(int(r['new'])==0 for r in csv.DictReader((trial/'intersection.csv').open()))
image=Image.new('RGB',(1430,993),bg);pen=ImageDraw.Draw(image)
label(pen,20,12,'V14.50　/　眼球与睑缘联动实验',28)
label(pen,638,20,'橙线为封图眼前缘　·　蓝色为眼表　·　单位为模型毫米',19,muted)
for col,step in enumerate([0,1,2]):
    x=20+col*468
    label(pen,x,65,['原位','前移 1 mm','前移 2 mm'][col],21,blue)
    for i,(key,phase,mag) in enumerate([('01_02',0,7),('07_01',0,4),('01_02',100,7)]):
        r=next(t for t in rows if t['view']==key and float(t['mm'])==2000)
        c=np.array([float(r[k]) for k in ('cx','cy','scale','yaw','pitch','roll')])
        v=study['v'][phase]+weights[:,None]*[0,0,step/mm]
        p=camera(v,c,mm/2000)
        center=np.array([155,162] if key=='01_02' else [235,243])
        p[:,:2]=(p[:,:2]-center)*mag+[218,139]
        im,_=render(p,0,453,270,mag*c[2],False)
        d=ImageDraw.Draw(im)
        if i==0:d.line([tuple((np.array(pt)-center)*mag+[218,139]) for pt in profile_data[key]['eye']],'#ff7131',4)
        d.rectangle((0,0,113,30),panel)
        label(d,6,1,['封图侧面','07 斜面','闭眼侧面'][i],16)
        image.paste(im,(x,107+284*i))
label(pen,22,963,'冻结相机与原始眨眼轨迹。侧面测量线为图像亮度边界，不能直接确定球心。',16,muted)
image.save(trial/'compare.png')
