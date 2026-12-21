"""Compare five fixed areas of the F09 control cage in frontal projection.

All highlights follow real cage edges. Traces stop at poles and are
selected once on the baseline, then reused by index on the trial.
"""
import argparse
from pathlib import Path
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import map_coordinates

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'v73/studio'))
from historical_views import W, H, raster, barycentric, require, unit


# Screen-left to screen-right. The camera never tracks moving vertices.
AREAS = (('左眉尾', -45., 10.), ('左面颊', -38., -14.),
         ('鼻根', 0., -1.), ('右面颊', 38., -14.), ('右眉尾', 45., 10.))
SCALE = 20.
PIVOT = np.array([0., -1.])
PAPER, TEXT, DIM = '#101d2a', '#f0f5fc', '#aabfd5'
COLOURS = ('#007767', '#c06716', '#0455ae')


def select(data):
    # A cage edge consists of four consecutive high-resolution segments.
    segments = data['cage'].reshape(-1,4,2)
    require(np.array_equal(segments[:,:3,1],segments[:,1:,0]), 'Expected ordered cage edges')
    endpoints = segments[:,[0,-1],[0,1]]
    # Find opposite outgoing edges using adjacency on the actual skin quads.
    # Seeds are selected according to screen position, never by displacement.
    from collections import defaultdict
    graph = defaultdict(dict)
    for index, chain in enumerate(segments):
        for line in (chain,chain[::-1,::-1]):
            a, b = line[0]
            graph[a][index] = b
    touching = defaultdict(set)
    q = data['q']
    active = set(graph)
    for j in range(4):
        part = q[np.isin(q[:,j],list(active))]
        for v,a,b in part[:,[j,(j+1)%4,(j+3)%4]]:
            touching[v,a].add(b)
            touching[v,b].add(a)
    def trace(index,zone,axis):
        ids = {index}
        for v in endpoints[index]:
            e = index
            while len(graph[v])==4:
                n = graph[v][e]
                other = [j for j,k in graph[v].items() if j!=e and k not in touching[v,n]]
                if len(other)!=1 or other[0] in ids:
                    break
                e = other[0]
                if not zone[e] or abs(d[e,axis])<.31:
                    break
                ids.add(e)
                a,b = endpoints[e]
                v = b if v==a else a
        return np.array(sorted(ids))

    p = data['world_mm']
    mid = p[endpoints].mean(1)
    d = np.diff(p[endpoints,:2],axis=1)[:,0]
    d = unit(d)
    types = np.zeros(len(segments),dtype=int)
    for name,x,y in AREAS:
        bridge = x==0
        local = mid[:,:2]-[x,y]
        zone = ((local[:,0]/(11 if bridge else 15))**2+(local[:,1]/11.)**2<1)&(mid[:,2]>45)
        for axis in range(2):
            offsets = (-5., 0., 5.) if bridge else (-5., 0., 5.)
            if y>0 and axis==1:
                offsets = (-7*np.sign(x), -2*np.sign(x), 2*np.sign(x))
            for offset in offsets:
                desired = np.zeros(2)
                desired[1-axis] = offset
                if not bridge and not axis:
                    desired[0] = -4*np.sign(x)
                cost = ((local-desired)**2).sum(1)+24*d[:,1-axis]**2
                idx = np.where(zone,cost,np.inf).argmin()
                require(zone[idx], 'No cage in selected area')
                chain = trace(idx,zone,axis)
                ids = chain[zone[chain]]
                # Restrict the highlight to the local run through this seed.
                types[ids[types[ids]==0]] = axis+1
    tags = np.repeat(types,4)
    for row in data['charts'][:,0]:
        rim = np.stack([row[:-1],row[1:]],axis=1)
        code = lambda e: e.min(1).astype(np.int64)*len(p)+e.max(1)
        found = np.isin(code(data['cage']),code(rim))
        require(int(found.sum())==len(rim), 'U0 must follow the control cage')
        tags[found] = 3
    return tags


def draw_skin(data, pivot=PIVOT, scale=SCALE, full_crop=True):
    # Four tiles keep peak memory bounded. Front orthographic camera with an
    # isotropic metric scale, untextured clay and area-weighted normals.
    p = data['world_mm']
    q = data['q']
    triangles = np.vstack([q[:,[0,1,2]], q[:,[0,2,3]], data['extra']])
    a,b,c = p[triangles].transpose(1,0,2)
    area = np.cross(b-a,c-a)
    n = np.zeros_like(p)
    for ids in triangles.T:
        np.add.at(n,ids,area)
    n = unit(n)
    projected = np.c_[(p[:,:2]-pivot)*[scale,-scale]+[W,H],p[:,2]-p[:,2].min()+1.]
    depth = np.empty((2*H,2*W))
    rgb = np.zeros((2*H,2*W,3),dtype=np.uint8)
    tri = projected[triangles]
    for top in (0,H):
        for left in (0,W):
            tile = tri-[left,top,0]
            z,idx,_ = raster(tile,2*len(q))
            depth[top:top+H,left:left+W] = z.reshape(H,W)
            pix = np.flatnonzero(z)
            y,x = np.divmod(pix,W)
            f = idx[pix]
            bary = np.stack(barycentric(tile,f,x,y),axis=1)
            normal = unit(np.einsum('ij,ijk->ik',bary,n[triangles[f]]))
            normal[normal[:,2]<0] *= -1.
            value = np.clip(161+77*(normal@[0.,.54,.84])+14*normal[:,2],70,249)
            rgb[top+y,left+x] = value[:,None]*[.978,.988,1.]
    if full_crop:
        require(depth.min()>0., 'Unexpected background in the fixed crop')
    else:
        rgb[depth==0] = [211,216,233]
    return Image.fromarray(rgb), depth, projected


def lines(img, depth, p, segments, tags, colour):
    a,b = p[segments].transpose(1,0,2)
    keep = ((np.maximum(a,b)[:,:2]>=0).all(1)&(np.minimum(a,b)[:,:2]<[2*W,2*H]).all(1))
    a,b,tags = a[keep],b[keep],tags[keep]
    samples = np.linspace(a,b,32,axis=1)
    x,y,z = samples.transpose(2,0,1)
    surface = map_coordinates(depth,[y,x],order=1,cval=np.inf)
    visible = z>=surface-.055
    draw = ImageDraw.Draw(img)
    for tier in range(4):
        ink = ('#858995' if not tier else COLOURS[tier-1] if colour else '#454e5a')
        thick = (1,3,3,5)[tier]
        for i in np.flatnonzero((tags==tier)&visible.any(1)):
            cut = np.diff(np.r_[False,visible[i],False].astype(int))
            for u,v in zip(np.flatnonzero(cut>0),np.flatnonzero(cut<0)-1):
                if u>=v:
                    continue
                p0,p1 = np.rint(samples[i,[u,v],:2]).astype(int)
                draw.line((tuple(p0),tuple(p1)),fill=ink,width=thick)
                if thick>=3:
                    r = thick//2
                    for cx,cy in (p0,p1):
                        draw.ellipse((cx-r,cy-r,cx+r,cy+r),fill=ink)
    return img


def sheet(args,views):
    margin, gap = 28, 12
    width = 2000
    dest = Image.new('RGB',(width,1380),PAPER)
    draw = ImageDraw.Draw(dest)
    fonts = {s:ImageFont.truetype(str(args.font),s) for s in (19,21,23,35)}
    def label(x,y,value,size=19,colour=TEXT,anchor='lt'):
        draw.text((x,y),value,font=fonts[size],fill=colour,anchor=anchor)
    label(28,23,'眼周走线   /   正面五区',35)
    label(28,81,'同一机位和比例，逐条对照相同的网格边。颜色只标示走向。',21,DIM)
    for i,(name,ink) in enumerate(zip(('横向走线','纵向走线','上睑外缘'),COLOURS)):
        x = 1328+i*219
        draw.rounded_rectangle((x,37,x+195,87),9,fill='#eaf0f7')
        draw.line((x+16,62,x+56,62),fill=ink,width=5)
        label(x+72,52,name,21,PAPER)
    old, new = args.previous,args.label
    def draw_view(image,x,y,w,h):
        dest.paste(image.resize((w,h),Image.Resampling.LANCZOS),(x,y))
    cw = (width-2*margin-gap)//2
    for j,(image,title) in enumerate(zip(views,(old+'    /    调整前', new+'    /    调整后'))):
        x = margin+j*(cw+gap)
        label(x,134,title,23)
        draw_view(image,x,177,cw,round(cw*H/W))
    col = (width-2*margin-4*gap)//5
    for i,(name,cx,cy) in enumerate(AREAS):
        x = margin+i*(col+gap)
        label(x,728,f'0{i+1}    {name}',21)
        u,v = np.rint(([cx,cy]-PIVOT)*[SCALE,-SCALE]+[W,H]).astype(int)
        for j,(image,title) in enumerate(zip(views,(old,new))):
            piece = image.crop((u-320,v-230,u+320,v+230))
            top = 772+282*j
            draw_view(piece,x,top,col,round(col*460/640))
            size = round(draw.textlength(title,font=fonts[19]))+22
            draw.rounded_rectangle((x+7,top+7,x+7+size,top+39),5,fill=PAPER)
            label(x+18,top+14,title)
    label(margin,1342,'按正面画面区分左右。灰色细线为实际控制笼，粗线沿相邻控制边追踪，到分叉处停止。隐藏边通过皮肤深度检查剔除。',19,DIM)
    dest.save(args.out/'five.png')


def main(args):
    require(not args.out.exists(),'Use a fresh output directory')
    with np.load(args.baseline,allow_pickle=False) as f, np.load(args.candidate,allow_pickle=False) as g:
        old,new = dict(f),dict(g)
    for key in ('q','cage','charts','extra','frame','counts'):
        require(np.array_equal(old[key],new[key]),'Pose or topology mismatch')
    require(int(old['frame'])==9,'Expected F09')
    tags = select(old)
    print('Cage segments by family',np.bincount(tags),flush=True)
    panels = []
    for i,data in enumerate((old,new)):
        panel = lines(*draw_skin(data),data['cage'],tags,i>0)
        panels.append(panel)
    args.out.mkdir(parents=True,exist_ok=False)
    sheet(args,panels)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ('baseline','candidate','out'):
        parser.add_argument(k,type=Path)
    parser.add_argument('--font',type=Path,required=True)
    parser.add_argument('--previous',default='74C')
    parser.add_argument('--label',default='74')
    main(parser.parse_args())
