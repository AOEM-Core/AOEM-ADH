"""Orthographic clay and cutaway views from a pair of evaluated closed meshes.

python support_view.py BEFORE.npz AFTER.npz NEW_DIR CJK_FONT BEFORE_LABEL AFTER_LABEL
"""
import argparse
from pathlib import Path
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from historical_views import barycentric, unit


def zpass(p, tri, w, h):
    q = p[tri]
    lo = np.maximum(np.ceil(q[:, :, :2].min(1)).astype(int), 0)
    hi = np.minimum(np.floor(q[:, :, :2].max(1)).astype(int), [w-1, h-1])
    dx, dy = np.maximum(0, hi-lo+1).T
    end = np.cumsum(dx*dy)
    depth = np.full(w*h, -np.inf)
    ids = np.zeros(w*h, np.int32)
    for start in range(0, end[-1], 300000):
        i = np.arange(start, min(end[-1], start+300000))
        f = np.searchsorted(end, i, side='right')
        t = i-end[f]+dx[f]*dy[f]
        x, y = lo[f, 0]+t%dx[f], lo[f, 1]+t//dx[f]
        b = np.stack(barycentric(q, f, x, y), axis=1)
        mask = (b >= -1.e-10).all(axis=1)
        loc = (y*w+x)[mask]
        z = (b[mask]*q[f[mask], :, 2]).sum(axis=1)
        np.maximum.at(depth, loc, z)
        keep = z == depth[loc]
        ids[loc[keep]] = f[mask][keep]
    return depth.reshape(h, w), ids.reshape(h, w)


def render(scene, eye, pivot, yaw, width):
    w, h = 2*width, 2*int(.66*width)
    s, c = np.sin(np.deg2rad(yaw)), np.cos(np.deg2rad(yaw))
    scale = w / 43.
    p = (scene['world_mm']-pivot) @ np.array([[c, 0., s], [0., -1., 0.], [-s, 0., c]])
    p = p*scale + [(w-1)/2, (h-1)/2, 0]
    q = scene['q']
    tri = np.vstack((q[:, [0, 1, 2]], q[:, [0, 2, 3]]))
    # The visualisation uses the entire independently rasterised near globe
    # through the opaque skin. The far globe cannot tint the nasal area.
    depth, ids = zpass(p, tri, w, h)
    globe, _ = zpass(p, eye, w, h)
    a, b, e = p[tri].transpose(1, 0, 2)
    normal = np.zeros_like(p)
    face_n = np.cross(b-a, e-a)
    for k in tri.T:
        np.add.at(normal, k, face_n)
    normal = unit(normal)
    y, x = np.where(np.isfinite(depth))
    f = ids[y, x]
    weights = np.stack(barycentric(p[tri], f, x, y), axis=1)
    n = unit(np.einsum('ij,ijk->ik', weights, normal[tri[f]]))
    n *= np.where(n[:, 2:] < 0., -1., 1.)
    # Fixed soft key and fill for both meshes. Identical response curves.
    light = 144 + 89*(n @ [-.38, -.64, .66]) + 19*(n @ [.82, .1, .56])
    light += 11*np.maximum(n @ [-.16, -.36, .92], 0.)**10
    rgb = np.full((h, w, 3), [213, 216, 228], np.uint8)
    rgb[y, x] = np.clip(light[:, None]+[0, 0, 3], 64, 251)
    plain = Image.fromarray(rgb).resize((w//2, h//2), Image.Resampling.LANCZOS)
    mask = np.isfinite(globe) & np.isfinite(depth)
    opacity = .5*np.exp(-np.maximum(0., (depth[mask]-globe[mask])/scale)/9.)
    rgb[mask] = ((1.-opacity[:, None])*rgb[mask]+opacity[:, None]*[104, 172, 245]).astype(np.uint8)
    wire = Image.fromarray(rgb)
    draw = ImageDraw.Draw(wire)
    a, b = p[scene['cage']].transpose(1, 0, 2)
    keep = (np.minimum(a, b)[:, :2] < [w, h]).all(1) & (np.maximum(a, b)[:, :2] >= 0).all(1)
    for va, vb in zip(a[keep], b[keep]):
        count = max(2, int(np.linalg.norm((va-vb)[:2]))+1)
        line = np.linspace(va, vb, count)
        i, j = np.rint(line[:, :2]).astype(int).T
        inside = (i>=0)&(j>=0)&(i<w)&(j<h)
        visible = inside & (line[:, 2]>=depth[j.clip(0,h-1), i.clip(0,w-1)]-.08*scale)
        for start, stop in np.flatnonzero(np.diff(np.r_[False, visible, False])).reshape(-1,2):
            if stop-start>=2:
                draw.line([tuple(line[start,:2]),tuple(line[stop-1,:2])], fill='#444859', width=1)
    return plain, wire.resize((w//2,h//2), Image.Resampling.LANCZOS)


def main(opt):
    scenes = []
    for path in (opt.before, opt.after):
        with np.load(path, allow_pickle=False) as src:
            scenes.append({k:src[k] for k in ('q','cage','extra','world_mm','frame')})
    a, b = scenes
    if any(not np.array_equal(a[k], b[k]) for k in ('q','cage','extra','frame')):
        raise ValueError('Expected a common pose and topology')
    pts = a['world_mm']
    eye = a['extra'][(pts[a['extra'],0]>0).all(1)]
    if not np.array_equal(pts[np.unique(a['extra'])], b['world_mm'][np.unique(a['extra'])]):
        raise ValueError('The eyes must remain fixed')
    centre = pts[np.unique(eye)].mean(axis=0)
    pivot = centre+[1.,-2.,7.]
    width = opt.width
    h = int(width*.66)
    bg = '#132133'
    sheets = [Image.new('RGB',(width*2+4,2*h+186),bg) for _ in range(2)]
    for mode, sheet in enumerate(sheets):
        draw = ImageDraw.Draw(sheet)
        def text(x,y,title,size,color='#ecf3fc'):
            draw.text((x,y),title,font=ImageFont.truetype(str(opt.font),size),fill=color,anchor='lt')
        text(16,15,'闭眼    /    '+('眼球透视与眼周布线' if mode else '下睑与面颊过渡'),25)
        text(16,2*h+151,('蓝色显示近侧眼球网格的透视投影，深浅不代表实测厚度。' if mode else
                            '同机位、同光照、同尺度的网格白模。下睑到面颊的明暗随表面法线变化。'),16,'#b5c7dc')
        for row,yaw in enumerate((35,68)):
            for i,label in enumerate((opt.left,opt.right)):
                text(i*(width+4)+16,61+row*(h+42),label+'     /     '+str(yaw)+'°',19,
                     '#d4e0ee' if not i else '#71e7db')
    for i,d in enumerate(scenes):
        for row,yaw in enumerate((35,68)):
            for sheet,panel in zip(sheets,render(d,eye,pivot,yaw,width)):
                sheet.paste(panel,(i*(width+4),92+row*(h+42)))
    opt.out.mkdir(parents=True,exist_ok=True)
    for sheet,file in zip(sheets,('support-clay.png','support.png')):
        with (opt.out/file).open('xb') as f:
            sheet.save(f,format='PNG')
        print(opt.out/file)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ('before','after','out','font'):
        cli.add_argument(k,type=Path)
    cli.add_argument('left')
    cli.add_argument('right')
    cli.add_argument('--width',type=int,default=652)
    main(cli.parse_args())
