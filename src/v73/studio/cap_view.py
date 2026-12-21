"""The projected cap below the measured central contact. Local assets only."""
from pathlib import Path
import sys
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from scipy.spatial import ConvexHull
from support_view import render
from section import measure


def run(data,out,font,title):
    p=data['world_mm']
    w=780
    h=int(.66*w)
    bg='#101e2e'
    sheet=Image.new('RGB',(w*2+4,h+232),bg)
    d=ImageDraw.Draw(sheet)
    def txt(x,y,s,n,c='#edf4ff',anchor='lt'):
        d.text((x,y),s,font=ImageFont.truetype(str(font),n),fill=c,anchor=anchor)
    txt(20,17,'闭眼   /   下睑覆盖范围',30)
    txt(w*2-16,23,title+'     ·     正面正交投影',20,'#becddc','rt')
    for i,side in enumerate((-1,1)):
        x=i*(w+4)
        top=104
        tri=data['extra']
        eye=tri[(p[tri,0]*side>0).all(1)]
        ball=p[np.unique(eye)]
        report=measure(data,side)[-1]
        centre=np.array(report['center_xyz'])
        pivot=centre+[0.,0.,7.]
        _,wire=render(data,eye,pivot,0,w)
        sheet.paste(wire,(x,top))
        scale=w/43
        ox=x+(w-1)/2
        oy=top+(h-1)/2
        ring=ball[ConvexHull(ball[:,:2]).vertices]
        curve=[(ox+(xx-centre[0])*scale,oy-(yy-centre[1])*scale) for xx,yy,_ in ring]
        d.line(curve+[curve[0]],fill='#386ead',width=2)
        highest=ball[:,1].max()
        floor=ball[:,1].min()
        seam=report['samples']['T']['point_xyz'][1]
        pct=(seam-floor)/(highest-floor)*100
        ys=oy-(np.array([highest,seam,floor])-centre[1])*scale
        text='画面左眼' if side<0 else '画面右眼'
        txt(x+20,70,text,21)
        txt(x+w-18,70,'1 区占球高  %.1f%%'%pct,21,'#70ead6','rt')
        gutter=x+73 if side<0 else x+w-73
        k=1 if side<0 else -1
        for y in ys:
            d.line([(gutter-k*9,y),(ox,y)],fill='#0a886e',width=2)
        d.line([(gutter,ys[0]),(gutter,ys[2])],fill='#0a886e',width=2)
        for n in (0,1):
            a,b=ys[n:n+2]
            d.rounded_rectangle((gutter-47,(a+b)/2-20,gutter+47,(a+b)/2+20),10,fill=bg)
            txt(gutter,(a+b)/2,('2   %.1f%%'%(100-pct) if n==0 else '1   %.1f%%'%pct),
                17,'#f1f7ff' if n==0 else '#70ead6','mm')
        for idx,n in enumerate(('2','1')):
            cy=np.mean(ys[idx:idx+2])
            d.ellipse((ox-16,cy-16,ox+16,cy+16),fill=bg)
            txt(ox,cy,n,20,'#f1f7ff' if idx==0 else '#70ead6','mm')
        d.ellipse((ox-5,ys[1]-5,ox+5,ys[1]+5),fill='#ffdc70',outline=bg,width=1)
        txt(x+20,h+126,'球高  %.2f mm       1 区高度  %.2f mm       2 区高度  %.2f mm'%(
            highest-floor,seam-floor,highest-seam),20)
    txt(20,h+175,'蓝色为真实眼球网格的正面投影。黄点为过球心切面与闭合接触边的交点。绿线标出球顶、接触点和球底的高度。',18,'#c1d2e4')
    txt(20,h+204,'1 区只计接触点以下的竖向高度。百分比不表示表面积或体积，长度采用模型毫米。',16,'#a5bed4')
    with out.open('xb') as f:
        sheet.save(f,format='PNG')


if __name__=='__main__':
    with np.load(sys.argv[1]) as src:
        run(dict(src),Path(sys.argv[2]),sys.argv[3],sys.argv[4])
