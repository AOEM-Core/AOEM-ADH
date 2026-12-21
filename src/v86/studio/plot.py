"""Orthographic projection of indexed terminal strips, with no hidden-line removal."""
import sys
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from pathlib import Path
def plot(paths,font,labels,out):
    im=Image.new('RGB',(3200,2350),'#101d2d')
    dr=ImageDraw.Draw(im)
    def text(x,y,s,size,color='#eef4ff'):
        dr.text((x,y),s,font=ImageFont.truetype(font,size),fill=color)
    text(85,48,'外眼角  /  睑缘与四排支撑线',76)
    text(85,170,'45° 正交投影   ·   两侧统一朝外显示   ·   显示全部选定边，未消隐   ·   数值为末八段三维边长的变异系数',39,'#abbed4')
    for col,path in enumerate(paths):
        with np.load(path) as d:
            p=d['world_mm']
            text(90+col*1560,268,labels[col],56)
            for row,side in enumerate((-1,1)):
                x,y=80+1560*col,380+965*row
                dr.rounded_rectangle((x,y,x+1480,y+915),32,fill='#1a2c43')
                text(x+45,y+26,['正面图左眼','正面图右眼'][row],40)
                for idx,key in enumerate(('charts','lower')):
                    grid=next(g for g in d[key] if side*p[g[0,-1],0]>0)
                    xyz=p[grid[:5,-9:]]
                    delta=xyz-xyz[0,-1]
                    pts=np.stack([(side*delta[:,:,0]-delta[:,:,2])/np.sqrt(2),-delta[:,:,1]],2)*183+[x+940,y+390]
                    color=['#50ddc8','#ffb464'][idx]
                    for line in list(pts[1:])+list(pts.transpose(1,0,2)):
                        dr.line([tuple(t) for t in line],fill='#8fa5bb',width=4)
                    dr.line([tuple(t) for t in pts[0]],fill=color,width=8)
                    for a,b in pts[0]:
                        dr.ellipse((a-10,b-10,a+10,b+10),fill=color)
                    edges=np.linalg.norm(np.diff(xyz[0],axis=0),axis=1)
                    text(x+45+idx*700,y+820,('上睑' if not idx else '下睑')+f'   {edges.std()/edges.mean():.1%}',44,color)
    with Path(out).open('xb') as f: im.resize((1600,1175),Image.Resampling.LANCZOS).save(f,format='PNG')
if __name__=='__main__': plot(sys.argv[1:3],sys.argv[3],sys.argv[4:6],sys.argv[6])

