"""Compare the same projected upper rim stations without shading."""
import json,sys
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont
def read(path):
    data=[json.loads(s) for s in Path(path).read_text().splitlines()]
    return sorted([r for r in data if r['yaw']==73 and r['pitch']==0],key=lambda r:r['side'])
def plot(before,after,font,out,old,new):
    img=Image.new('RGB',(2800,1500),'#101b2a')
    d=ImageDraw.Draw(img)
    def label(x,y,s,size=34,col='#e1edff'):
        d.text((x,y),s,font=ImageFont.truetype(font,size),fill=col)
    label(80,48,'闭眼上睑外缘   /   73° 水平投影',58)
    colors=['#b4c6df','#4adcca','#ffa955']
    for i,s in enumerate((old,new,'参考蓝线')):
        label(90+415*i,161,'━  '+s,42,colors[i])
    label(1450,165,'按投影宽度归一化，均值对齐，纵横等比',38)
    for i,(a,b) in enumerate(zip(read(before),read(after))):
        x=70+i*1360
        d.rounded_rectangle((x,270,x+1300,1420),30,fill='#1a2b40')
        label(x+55,305,['画面左眼','画面右眼'][i],45)
        for seq,color in zip([a['trace'],b['trace'],a['guide']],colors):
            pts=list(zip(x+76+np.linspace(0,1148,len(seq)),552-np.array(seq)*1148/.84))
            d.line(pts,fill=color,width=5)
        label(x+50,750,'鼻侧 → 眼尾     各段方向角（°）',36)
        for j,t in enumerate([old,new,'参考']):
            label(x+50,843+93*j,t,34,colors[j])
        ref=np.degrees(np.arctan(np.diff(np.array(a['guide'])[::42])/.105))
        for j,seq in enumerate((a['angles'],b['angles'],ref)):
            for k,v in enumerate(seq):
                label(x+210+132*k,843+93*j,f'{v:.1f}',34,colors[j])
        label(x+50,1190,'平均绝对角差',36)
        label(x+50,1260,f"{a['angle_mae']:.2f}°   →   {b['angle_mae']:.2f}°",50,colors[1])
    with Path(out).open('xb') as f: img.resize((1400,750),Image.Resampling.LANCZOS).save(f,format='PNG')
if __name__=='__main__': plot(*sys.argv[1:])
