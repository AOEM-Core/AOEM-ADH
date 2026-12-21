"""Plot the measured sagittal samples in a common tip-relative mm frame."""
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
import numpy as np
import sys,csv
folder,font=map(Path,sys.argv[1:])
with (folder/'depth.csv').open() as file: info=list(csv.DictReader(file))
for side in (1,-1):
    W,H=1520,944
    bg='#111b2a';fg='#e4edf9';muted='#aabbd3';eye='#7cbaff';skin='#67e0c4';nose='#ffbd7c'
    page=Image.new('RGB',(2*W,2*H),bg)
    draw=ImageDraw.Draw(page)
    def txt(x,y,val,size=19,fill=fg,anchor='lt'):
        draw.text((x*2,y*2),str(val),font=ImageFont.truetype(str(font),size*2),fill=fill,anchor=anchor)
    def line(x,y,a,b,c,w=1):
        draw.line((2*x,2*y,2*a,2*b),fill=c,width=int(w*2))
    txt(44,29,'芽   /   闭眼侧剖对照',34)
    txt(1474,43,'X '+('+' if side>0 else '−')+'     •     同尺度   /   鼻尖对齐   /   模型毫米',19,muted,'rt')
    for x,c,name in [(46,skin,'过球心的面部外表面'),(373,eye,'眼球截面'),(574,nose,'正中鼻梁投影（另一切面）')]:
        line(x,104,x+36,104,c,3)
        txt(x+46,94,name,19,c)
    txt(1475,94,'← 面前方     ·     每格 5 mm',18,muted,'rt')
    for k,name in enumerate(('V13','V14.69')):
        data=np.loadtxt(folder/f'{name}_{side}.csv',delimiter=',',skiprows=1)
        row=next(r for r in info if r['branch']==name and int(r['x_sign'])==side)
        val=lambda s:float(row[s])
        left=45+k*740
        top=205
        draw.rounded_rectangle((2*(left-14),282,2*(left+716),1704),radius=28,fill='#19273a')
        txt(left+12,158,['V13   /   WrapHead2   ·   第 9 帧','V14.69   /   GNM   ·   静态候选'][k],24)
        x=lambda z:left+22-z*13
        y=lambda h:top+(50-h)*13
        for t in range(0,51,5):
            line(x(-t),y(50),x(-t),y(5),'#30425b')
            txt(x(-t),y(5)+12,t,15,muted,'mt')
        for t in range(5,51,5):line(x(0),y(t),x(-50),y(t),'#30425b')
        cy=val('cy')
        rows=data[np.isfinite(data[:,2])&np.isfinite(data[:,3])]
        ring=[(x(z)*2,y(t+cy)*2) for t,z in np.vstack([rows[:,[0,2]],rows[::-1][:,[0,3]]])]
        draw.polygon(ring,fill='#203e5c')
        draw.line(ring+[ring[0]],fill=eye,width=5)
        for col,color in ((4,nose),(1,skin)):
            points=[(x(z)*2,y(t+cy)*2) for t,z in data[:,[0,col]] if np.isfinite(z)]
            draw.line(points,fill=color,width=6)
        cx=x(val('cz'));yc=y(cy)
        for u in np.arange(x(0),cx-8,10):line(u,yc,u+5,yc,'#ccd9ed')
        line(cx-8,yc,cx+8,yc,fg,2);line(cx,yc-8,cx,yc+8,fg,2)
        txt(cx+12,yc-29,'C',19)
        txt(cx-6,yc+23,'R ≈ %.2f'%val('radius'),20,eye,'mt')
        txt(left+22,819,'距鼻尖向后',15,muted)
        txt(left+190,819,'球心  %.2f'%(-val('cz')),18)
        txt(left+350,819,'眼表  %.2f'%(-val('eye_axial')),18,eye)
        txt(left+520,819,'皮肤  %.2f'%(-val('skin_axial')),18,skin)
    txt(43,869,'横轴为深度，两个图的高度基准相同。十字为后半球拟合中心，轮廓取自网格切片。',19,fg)
    txt(43,904,'眼表到皮肤的轴向距离包含中间空隙，不能直接当作眼睑组织厚度。尺寸仅用于模型比较。',18,muted)
    page.resize((W,H),Image.Resampling.LANCZOS).save(folder/f'section{side}.png')
