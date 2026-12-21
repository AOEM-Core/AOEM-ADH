"""Match a right-facing orthographic Studio pose and show two cage details."""
import argparse
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from five import draw_skin, lines, PAPER, DIM, TEXT


def side(data, yaw, pitch):
    a,b = np.radians([yaw,pitch])
    c,s,d,t = np.cos(a),np.sin(a),np.cos(b),np.sin(b)
    rotation = np.array([[c,0,s],[s*t,d,-c*t],[-s*d,t,c*d]])
    p = data['world_mm']
    obj = dict(data,world_mm=p@rotation.T)
    pic,depth,xyz = draw_skin(obj,pivot=[37.,-34.],scale=11.6,full_crop=False)
    edges = data['cage']
    tags = np.zeros(len(edges),int)
    # Keep the same vertex intervals in both panels, with a full upper rim.
    def codes(v):
        return v.min(1).astype('int64')*len(p)+v.max(1)
    cage = codes(edges)
    for chart in data['charts']:
        for j in [0,4,8]:
            row = chart[j] if j==0 else chart[j,11:69]
            mask = np.isin(cage,codes(np.c_[row[:-1],row[1:]]))
            if mask.sum()!=len(row)-1:
                raise ValueError('Missing guide edge')
            tags[mask] = 3 if not j else 2
    lines(pic,depth,xyz,edges,tags,True)
    rim = next(row for row in data['charts'][:,0] if p[row[0],0]<0)
    return pic, np.ptp(p[rim,2])


def compare(args):
    canvas = Image.new('RGB',(1836,1370),PAPER)
    d = ImageDraw.Draw(canvas)
    def text(x,y,words,n=21,ink=TEXT,anchor='lt'):
        d.text((x,y),words,font=ImageFont.truetype(str(args.font),n),fill=ink,anchor=anchor)
    text(25,20,'侧面走线    /    外眼角至颞部、下颌底',33)
    text(1810,30,f'右向正交投影    ·    偏航 {args.yaw:.2f}°    俯仰 {args.pitch:.2f}°',21,DIM,'rt')
    for i,(name,path) in enumerate(((args.before,args.old),(args.after,args.new))):
        with np.load(path,allow_pickle=False) as f:
            pic,span = side(dict(f),args.yaw,args.pitch)
        x=24+i*900
        text(x,89,name+'    /    '+('调整前','调整后')[i],24)
        text(x+882,93,'完整上睑外缘前后跨度   %.2f 模型毫米'%span,21,'#83e7d6','rt')
        for j,(title,crop) in enumerate([('外眼角与颞部',(1090,64,2060,632)),('下颌与颈部',(980,906,1950,1368))]):
            top = [137,710][j]
            piece = pic.crop(crop)
            h = round(882*piece.height/piece.width)
            canvas.paste(piece.resize((882,h),Image.Resampling.LANCZOS),(x,top))
            d.rounded_rectangle((x+12,top+12,x+192,top+53),6,fill=PAPER)
            text(x+26,top+21,title,20)
    text(24,1182,'蓝线沿同一条上睑外缘贯穿至眼角，橙线沿两排上睑支撑边。灰线取自原控制笼。',23)
    text(24,1238,'两列共用截图估计机位。跨度按同组顶点沿头部前后轴的最大值减最小值计算，和投影的可见线长有区别。',21,DIM)
    text(24,1291,'下排仅调整控制边的位置，检查下颌至颈部的转向。',21,DIM)
    with args.out.open('xb') as f:
        canvas.save(f,format='PNG')


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    for key in ('old','new','out','font'):
        cli.add_argument(key,type=Path)
    cli.add_argument('--before',default='74C')
    cli.add_argument('--after',required=True)
    cli.add_argument('--yaw',type=float,required=True)
    cli.add_argument('--pitch',type=float,required=True)
    compare(cli.parse_args())
