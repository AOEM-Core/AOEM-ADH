"""Render the near-profile clay strip and overlay two measured intensity paths."""
from pathlib import Path
import sys,json
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from track import render,W,H

def detail(data,record,font,out):
    side=record['side']
    c,s=np.cos(np.radians(record['yaw'])),np.sin(np.radians(record['yaw']))
    p=data['world_mm']
    q=data['q']
    xyz=p@np.array([[side*c,0.,side*s],[0.,1.,0.],[-s,0.,c]])
    faces=np.vstack([q[:,[0,1,2]],q[:,[0,2,3]],data['extra']])
    g=next(g for g in data['charts'] if side*p[g[0,36],0]>0)
    top=xyz[g[0,record['start']:65]]
    clay,scale,center,eye=render(xyz,faces,len(q)*2,top)
    x=np.linspace(top[0,0],top[-1,0],401)[32:369]
    xx=(x-center[0])*scale+W/2
    raw=np.array(record['raw_y_abs'])
    tracked=np.array(record['tracked_y_abs'])
    yy=(center[1]-np.array([raw,tracked]))*scale+H/2
    u=int(xx[-1])-410
    v=int(yy[0,-1])-107
    panel=Image.fromarray(clay.astype('uint8')).crop((u,v,u+520,v+250)).resize((1040,500)).convert('RGB')
    im=Image.new('RGB',(1040,1180),'#122037')
    im.paste(panel,(0,75))
    im.paste(panel,(0,650))
    d=ImageDraw.Draw(im)
    f=ImageFont.truetype(font,28)
    d.text((24,18),'86C   /   86.84°   ·   画面左眼外眦   ·   实际网格白模',font=f)
    for i,(name,color) in enumerate([('逐列最暗点','#ffaf5c'),('连续追踪','#00897f')]):
        d.text((24+i*380,593),name,font=f,fill=color if not i else '#69eed6')
        d.line(list(zip((xx-u)*2,(yy[i]-v)*2+650)),fill=color,width=3)
    edge=(center[1]-np.interp(x,top[:,0],top[:,1]))*scale+H/2
    d.line(list(zip((xx-u)*2,(edge-v)*2+650)),fill='#7350cf',width=3)
    d.text((730,593),'上睑网格边投影',font=f,fill='#c6acff')
    with Path(out).open('xb') as f: im.save(f,format='PNG')

if __name__=='__main__':
    r=next(json.loads(l) for l in Path(sys.argv[2]).read_text().splitlines() if json.loads(l)['side']==-1)
    with np.load(sys.argv[1]) as d: detail(d,r,*sys.argv[3:])

