"""Orthographic projection of selected real cage rows, without hidden-line removal."""
from PIL import Image,ImageDraw,ImageFont
import numpy as np
import sys
from pathlib import Path

def render(before,after,font,dest):
    im=Image.new('RGB',(2800,1700),'#101927')
    draw=ImageDraw.Draw(im)
    def text(x,y,msg,size=34,color='#dce8f4'):
        draw.text((x,y),msg,font=ImageFont.truetype(font,size),fill=color)
    text(55,32,'上睑支撑线    /    静态网格正交投影',54)
    text(58,130,'青色  睑缘',36,'#45dfce')
    text(375,130,'橙色  第 4、8 排',36,'#ffb469')
    text(900,130,'左右按正面画面区分   ·   各组同尺度   ·   未消隐',34)
    models=[np.load(v) for v in (before,after)]
    for col,(sign,yaw) in enumerate([(-1,0),(1,0),(-1,73),(1,73)]):
        a=np.radians(yaw)
        x=30+col*690
        text(x+15,212,('画面左' if sign<0 else '画面右')+f'     {yaw}°',38)
        for index,d in enumerate(models):
            p=d['world_mm']
            g=next(g for g in d['charts'] if sign*p[g[0,36],0]>0)
            v=p[g[:17,12:65]]
            u=sign*v[:,:,0]*np.cos(a)-v[:,:,2]*np.sin(a)
            if yaw==0 and sign<0: u=-u
            if yaw: u=u[:,13:];v=v[:,13:]
            scale=18 if yaw==0 else 31
            yy=290+index*685
            if not index: cx=(u[0].min()+u[0].max())/2;cy=v[0,:,1].min()
            xy=np.stack([x+335+(u-cx)*scale,yy+438-(v[:,:,1]-cy)*scale],2)
            draw.rounded_rectangle((x,yy,x+665,yy+652),22,'#1b293c')
            text(x+24,yy+15,str(Path((before,after)[index]).parent.name)+Path((before,after)[index]).stem,29)
            for line in xy.transpose(1,0,2)[:,::2]:
                draw.line(list(map(tuple,line)),fill='#4a5c73',width=2)
            for i in range(16,-1,-2):
                color={0:'#45dfce',4:'#ffb469',8:'#ffb469'}.get(i,'#798fa8')
                draw.line(list(map(tuple,xy[i])),fill=color,width=6 if i in (0,4,8) else 2)
            for k in (4,8):
                pts=p[g[k,21:57]]
                ang=np.degrees(np.arctan2(np.diff(pts[:,1]),np.abs(np.diff(pts[:,0]))))
                if not yaw:
                    text(x+26,yy+515+52*(k//4-1),f'第 {k} 排   相邻段平均转角  {abs(np.diff(ang)).mean():.2f}°',30)
    with Path(dest).open('xb') as f:
        im.resize((1540,935),Image.Resampling.LANCZOS).save(f,format='PNG')
if __name__=='__main__': render(*sys.argv[1:])


