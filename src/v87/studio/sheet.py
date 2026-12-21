"""Compare normalized visible tracks. Only the original view is a fit target."""
import sys,json
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from pathlib import Path

def sheet(rows,font,output,label):
    im=Image.new('RGB',(3200,2360),'#0d1826')
    d=ImageDraw.Draw(im)
    def text(x,y,s,size=34,color='#d9e7f6'):
        d.text((x,y),s,font=ImageFont.truetype(font,size),fill=color)
    text(80,50,label+'   /   闭眼弧线与观察角度',68)
    text(82,160,'同一静态网格   ·   鼻侧 → 眼尾   ·   取样段 8% 至 92%   ·   以投影宽度归一化，均值对齐，纵横等比',39)
    colors=['#63e6ca','#ffb45f','#97a4ff']
    for i,name in enumerate(['画面左眼','画面右眼','原参考蓝线']):
        text(85+i*420,240,'━  '+name,40,colors[i])
    text(1540,244,'首段角度为正表示向眼尾上升，负值表示下降',36)
    for idx in range(6):
        a,b=rows[2*idx:2*idx+2]
        x=75+1545*(idx%2)
        y=355+610*(idx//2)
        title=f"偏航 {a['yaw']:g}°    俯仰 {a['pitch']:+g}°"
        d.rounded_rectangle((x,y,x+1500,y+568),34,fill='#18293d')
        text(x+50,y+34,title,43)
        if idx==2: text(x+1160,y+43,'原对照机位',34,colors[2])
        d.line((x+70,y+280,x+1430,y+280),fill='#38526b',width=2)
        for track,col in [(a['guide'],colors[2]),(a['trace'],colors[0]),(b['trace'],colors[1])]:
            pts=list(zip(np.linspace(x+70,x+1430,len(track)),y+280-np.array(track)*1360/.84))
            d.line(pts,fill=col,width=6)
        for i,r in enumerate([a,b]):
            text(x+60+430*i,y+472,f"首段 {r['angles'][0]:+.2f}°",37,colors[i])
        text(x+934,y+472,f"上睑起点序号 {a['start']} / {b['start']}",34)
    text(80,2210,'蓝线取自同一张参考图。其他机位只用于观察投影变化。各机位取样范围不同，首段对应的网格点也会改变。',37)
    with Path(output).open('xb') as f: im.resize((1600,1180),Image.Resampling.LANCZOS).save(f,format='PNG')

if __name__=='__main__':
    sheet([json.loads(line) for line in Path(sys.argv[1]).read_text().splitlines()],*sys.argv[2:])

