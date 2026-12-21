"""Native-mesh sagittal sections. Usage: section.py PATCH.npz OUT_DIR FONT LABEL."""
from pathlib import Path
import sys
import json
from collections import defaultdict
from functools import lru_cache
import numpy as np
from PIL import Image, ImageDraw, ImageFont


def intersect(points, triangles, x):
    a = points[triangles, 0] > x
    indices = np.where(a.any(1) & ~a.all(1))[0]
    t = triangles[indices]
    b = a[indices]
    e = np.stack((t, np.roll(t, -1, axis=1)), axis=-1)
    edges = np.sort(e[b != np.roll(b, -1, axis=1)], axis=1)
    u, v = points[edges.T]
    frac = (x-u[:, 0])/(v[:, 0]-u[:, 0])
    pos = u[:, 1:] + (v[:, 1:]-u[:, 1:])*frac[:, None]
    keys = [tuple(map(int, edge)) for edge in edges]
    adj = defaultdict(list)
    for i, j in zip(keys[::2], keys[1::2]):
        adj[i].append(j)
        adj[j].append(i)
    return pos.reshape(-1, 2, 2), adj, dict(zip(keys, pos))


def paths(row, points):
    e = np.stack([row[:, :-1], row[:, 1:]], axis=2).reshape(-1, 2)
    matches = [tuple(sorted((int(u), int(v)))) for u,v in e
               if tuple(sorted((u,v))) in points]
    if len(matches) != 1:
        raise ValueError('Expected a single intersected guide segment')
    return matches[0]


def trace(start, sign, adj, pos, stop):
    halves = []
    for first in adj[start]:
        ids = [start, first]
        while sign*(pos[ids[-1]][0]-stop)<0 and len(ids) < 512:
            options = [n for n in adj[ids[-1]] if n!=ids[-2]]
            if len(options)!=1 or options[0] in ids:
                break
            ids.append(options[0])
        halves.append(ids)
    if len(halves)!=2:
        raise ValueError('Expected a two-sided cut at the contact')
    halves.sort(key=lambda a: pos[a[1]][1],reverse=True)
    return [np.array([pos[i] for i in ids]) for ids in halves]


def at_height(segments, h):
    a,b = segments.transpose(1,0,2)
    m = (a[:,0]>h)!=(b[:,0]>h)
    u,v = a[m],b[m]
    return np.sort(u[:,1] + (v[:,1]-u[:,1])*(h-u[:,0])/(v[:,0]-u[:,0]))


def closed_eye(adj, pos):
    ids = [next(iter(adj))]
    while True:
        candidates = [j for j in adj[ids[-1]] if len(ids)==1 or j!=ids[-2]]
        node = candidates[0]
        if node==ids[0]:
            break
        if node in ids:
            raise ValueError('Branched eye surface')
        ids.append(node)
    if len(ids)!=len(adj):
        raise ValueError('Eye cut has multiple components')
    return np.array([pos[i] for i in ids+[ids[0]]])


def measure(p, side):
    xyz, q, tf = p['world_mm'],p['q'],p['extra']
    tf = tf[(xyz[tf,0]*side>0).all(axis=1)]
    eye = xyz[np.unique(tf)]
    rear = eye[eye[:,2] < np.median(eye[:,2])]
    c = np.linalg.lstsq(np.c_[2*rear, np.ones(len(rear))],
                        (rear**2).sum(1),rcond=None)[0][:3]
    radius = np.linalg.norm(rear-c,axis=1)
    points = xyz-c
    ball, links, verts = intersect(points,tf,0.)
    globe = closed_eye(links,verts)
    tris = np.vstack([q[:,[0,1,2]],q[:,[0,2,3]]])
    skin, adj, pos = intersect(points,tris,0.)
    nose = intersect(points,tris,-c[0])[0]
    rows = {f'U{i}':p['charts'][:,i] for i in (0,4,8)}
    rows['L0'] = p['lower'][:,0]
    rows['T'], rows['B'] = p['contact'].reshape(2,2,-1)
    ids = {k:paths(v,pos) for k,v in rows.items()}
    if ids['T']==ids['B']:
        raise ValueError('Welded contact')
    anchors = {k:pos[v] for k,v in ids.items()}
    seam = anchors['T']
    results = dict(center_xyz=c.tolist(), posterior_r=float(radius.mean()),
                   posterior_sd=float(radius.std()), units='model mm',
                   contact_separation=float(np.linalg.norm(anchors['T']-anchors['B'])),
                   samples={})
    curves = [trace(ids[k],s,adj,pos,seam[0]+s*5) for k,s in [('T',1),('B',-1)]]
    for k, point in dict(anchors,axis=np.array([0.,at_height(skin,0.)[-1]])).items():
        y,z = point
        e = at_height(ball,y)[-1]
        sample = dict(y_from_center=float(y), z_from_center=float(z),
                      point_xyz=(c+[0,y,z]).tolist(), eye_z=float(e),
                      point_minus_eye_z=float(z-e))
        if k!='axis':
            sample['edge'] = ids[k]
        if k not in ('T','B'):
            # An inner crossing is reported only when both traces bound
            # the measured layer and there are exactly two anterior hits.
            anterior = at_height(skin,y)
            anterior = anterior[anterior>0.]
            if len(anterior)==2 and abs(anterior[1]-z)<1.e-5:
                sample['inner_z'] = float(anterior[0])
                sample['inner_minus_eye_z'] = float(anterior[0]-e)
                sample['outer_minus_inner_z'] = float(z-anterior[0])
        results['samples'][k] = sample
    results['nose_z_on_axis'] = float(at_height(nose,0.)[-1])
    results['skin_minus_nose_z_on_axis'] = (results['samples']['axis']['z_from_center']
                                              - results['nose_z_on_axis'])
    return skin, nose, globe, anchors, curves, results


DARK, PAPER, GRID, INK, MUTED = '#0c1624','#142338','#283b53','#edf4fc','#a5bbcf'
BLUE, TEAL, ORANGE, YELLOW = '#71baff','#4ee3d5','#ffad5c','#fbe378'
S = 2


class Sheet:
    def __init__(self,w,h,color=PAPER):
        self.img = Image.new('RGB',(w*S,h*S),color)
        self.g = ImageDraw.Draw(self.img)

    def txt(self,x,y,s,sz=18,col=INK,anchor='lt'):
        self.g.text((round(x*S),round(y*S)),s,fill=col,anchor=anchor,font=font(sz))

    def line(self,pts,color,width=1):
        self.g.line([(round(x*S),round(y*S)) for x,y in pts],color,
                    width=round(width*S),joint='curve')

    def dot(self,pt,color,r=5):
        x,y = pt
        self.g.ellipse(((x-r)*S,(y-r)*S,(x+r)*S,(y+r)*S),
                       fill=color,outline=DARK,width=2*S)


def section(data,side,title):
    skin,nose,globe,A,curves,R = data
    Y,Z = A['T']
    page = Sheet(1800,1024,DARK)
    page.txt(38,28,title+'    /    闭眼中央矢状剖面',32)
    page.txt(1762,40,('正面画面左侧' if side<0 else '正面画面右侧')+
             '    ·    切面 X = %+.3f mm    ·    鼻朝左'%R['center_xyz'][0],20,MUTED,'rt')
    for i,(color,legend) in enumerate([(TEAL,'上睑外缘 U0'),(ORANGE,'上方支撑 U4、U8'),
                                       (YELLOW,'上下睑接触点 T'),(BLUE,'眼球网格'),(INK,'面部网格')]):
        x = 40+340*i
        page.line([(x,102),(x+34,102)],color,3)
        page.txt(x+47,92,legend,19,color)
    for detail in (False,True):
        left = 620 if detail else 35
        page.txt(left,152,'02    睑缘放大     /    每格 1 mm' if detail else
                 '01    过球心 C     /    每格 5 mm',20)
        w,h = (592,632) if detail else (560,632)
        panel = Sheet(w,h)
        scale,dy,dz,step = (80,Y+.65,Z+.15,1) if detail else (15,0,5,5)
        def loc(point):
            y,z = point
            return w/2-(z-dz)*scale,h/2-(y-dy)*scale
        for g in range(-30,31,step):
            x,y=loc((g,g))
            panel.line([(x,0),(x,h)],GRID,.65)
            panel.line([(0,y),(w,y)],GRID,.65)
        profile = list(map(loc,globe))
        panel.g.polygon([(round(x*S),round(y*S)) for x,y in profile],fill='#1c4062')
        panel.line(profile,BLUE,2.5)
        if detail:
            for sign,(outer,inner),color in zip((1,-1),curves,('#215153','#47404a')):
                if all(sign*(path[-1,0]-dy)>h/(2*scale) for path in (outer,inner)):
                    pts = list(map(loc,np.vstack([outer,inner[::-1]])))
                    panel.g.polygon([(round(x*S),round(y*S)) for x,y in pts],fill=color)
            for pair in curves:
                for i,trace_pts in enumerate(pair):
                    panel.line(list(map(loc,trace_pts)),INK if i else '#abc0d4',2)
        else:
            for pair in nose:
                if pair[:,1].min()>0:
                    panel.line(list(map(loc,pair)),'#9386c0',1.5)
            for pair in skin:
                panel.line(list(map(loc,pair)),INK,1.6)
            x,y = loc((0,0))
            for xi in range(12,int(x),12):
                panel.line([(xi,y),(xi+6,y)],MUTED)
            panel.line([(x-8,y),(x+8,y)],INK,2)
            panel.line([(x,y-8),(x,y+8)],INK,2)
            panel.txt(x+11,y-25,'C',19)
            panel.txt(x,y+33,'R ≈ %.3f mm'%R['posterior_r'],19,BLUE,'mt')
            panel.txt(w-18,15,'紫色为鼻梁正中切面的投影',17,'#c4b4eb','rt')
            panel.txt(w-18,h-22,'球心高度   /   皮肤比鼻梁%s %.3f mm'%
                      ('靠前' if R['skin_minus_nose_z_on_axis']>=0 else '靠后',
                       abs(R['skin_minus_nose_z_on_axis'])),16,MUTED,'rb')
        for k,col in [('U8',ORANGE),('U4',ORANGE),('U0',TEAL),('L0',INK),('T',YELLOW)]:
            x,y = loc(A[k])
            if detail:
                end = x+170 if k=='T' else 66
                off = -12 if k=='T' else 10 if k=='L0' else -11
                panel.line([(x,y),(end,y+off)],col,1.1)
                panel.txt(end+(8 if k=='T' else -8),y+off,k,19,col,'lm' if k=='T' else 'rm')
            panel.dot((x,y),col,6 if detail else 3.8)
        page.img.paste(panel.img,(left*S,198*S))
    x=1240
    page.txt(x,152,'03    交点相对球心的位置     /    mm',20)
    V=R['samples']
    page.txt(x,212,'交点',17,MUTED)
    for a,b in [(182,'向上 Y'),(295,'向前 Z'),(500,'到同高眼表 ΔZ')]:
        page.txt(x+a,212,b,17,MUTED,'rt')
    for i,(k,col) in enumerate([('U8',ORANGE),('U4',ORANGE),('U0',TEAL),('T',YELLOW),('L0',INK)]):
        a = V[k]
        y = 255+i*47
        page.line([(x,y-13),(x+511,y-13)],GRID)
        page.txt(x,y,k,20,col)
        for j,key in zip([182,295,500],['y_from_center','z_from_center','point_minus_eye_z']):
            page.txt(x+j,y,'%+.3f'%a[key],19,col,'rt')
    page.txt(x,511,'眼球表面到前方网格的轴向距离',20)
    for j,k in enumerate(('axis','U8','U4','U0','L0')):
        a = V[k]
        y = 557+39*j
        page.txt(x,y,'球心水平' if k=='axis' else k+' 高度',17,MUTED)
        if 'inner_z' in a:
            line = '内侧 %.3f    ·    外侧 %.3f'%(a['inner_minus_eye_z'],a['point_minus_eye_z'])
        else:
            line = '内侧交点不确定'
        page.txt(x+500,y,line,18,INK,'rt')
    page.line([(x,768),(x+511,768)],GRID)
    page.txt(x,792,'上下接触边交点间距',18,MUTED)
    gap=R['contact_separation']
    page.txt(x+500,792,('< 0.00001' if gap<1e-5 else '%.5f'%gap)+' mm',19,YELLOW,'rt')
    page.txt(38,862,'U0 是上睑外缘，U4 和 U8 是向眉侧数第 4、8 排采样点。L0 为下睑外缘。T 取两条独立接触边的切面交点。',19)
    page.txt(38,909,'切面穿过眼球后半部拟合球心，长度单位为模型毫米。轮廓由三角面与切面直接相交得到，内侧与外侧分别为同高度前方两次网格交点。',18,MUTED)
    page.txt(38,949,'ΔZ 沿前后轴测量，含眼表至内侧的间隙。局部截面无法确认完整内壁、组织法向厚度和接触带宽度。',18,MUTED)
    return page.img.resize((1800,1024),Image.Resampling.LANCZOS)


if __name__=='__main__':
    source, directory, font_path = map(Path,sys.argv[1:4])
    label = sys.argv[4]
    directory.mkdir(exist_ok=True,parents=True)

    @lru_cache(None)
    def font(size):
        return ImageFont.truetype(str(font_path),S*size)

    with np.load(source,allow_pickle=False) as patch:
        report = {}
        for sign in (-1,1):
            data = measure(patch,sign)
            report[str(sign)] = data[-1]
            with (directory/f'section{sign}.png').open('xb') as f:
                section(data,sign,label).save(f,format='PNG')
            print(sign,data[-1]['contact_separation'],data[-1]['samples']['axis'])
        with (directory/'section.json').open('x',encoding='utf-8') as f:
            json.dump(report,f,indent=2,allow_nan=False)
