"""Compare static meshes at the three archived perspective eye cameras.

Use trusted local NPZ snapshots in right/up/forward model millimetres. Reproject
geometry directly. Photographs and historical render pixels are not read.
"""
import argparse
import json
from pathlib import Path
import re

import numpy as np
from PIL import Image, ImageDraw, ImageFont


W, H = 1280, 688
ANGLES = (0, 42, 73)
PRINCIPAL = np.array([(W-1)/2, (H-1)/2])


def require(test, msg):
    if not test:
        raise ValueError(msg)


def mesh(path):
    with np.load(path, allow_pickle=False) as f:
        a = {k: f[k] for k in ('world_mm', 'q', 'extra', 'counts', 'frame')}
    p, q, e, n = (a[k] for k in ('world_mm', 'q', 'extra', 'counts'))
    require(n.shape == (3,) and n.dtype.kind in 'iu' and n.min() > 0 and
            p.shape == (sum(n), 3) and np.isfinite(p).all(), 'Expected a head and two globes')
    for faces, order, start, end in ((q, 4, 0, n[0]), (e, 3, n[0], len(p))):
        require(faces.ndim == 2 and faces.shape[1] == order and faces.dtype.kind in 'iu'
                and faces.min() >= start and faces.max() < end, 'Invalid face group')
    a['world_mm'] = p.astype(float)
    return a


def camera(yaw):
    # Horizontal sensor fit. Camera axes are right, down, and toward the target.
    a = np.radians(yaw)
    c, s = np.cos(a), np.sin(a)
    basis = np.array([[c, 0, -s], [0, -1, 0], [-s, 0, -c]])
    target = np.array([26., 3., 78.] if yaw else [0., 2., 78.])
    width = 70. if yaw else 105.
    return target - 600.*basis[2], basis, W*600./width


def raster(q, split):
    """Pixel centres, both windings, no culling. q is projected x, y, 1/z."""
    lo = np.maximum(np.ceil(q[:, :, :2].min(axis=1)).astype(int), 0)
    hi = np.minimum(np.floor(q[:, :, :2].max(axis=1)).astype(int), [W-1, H-1])
    dx, dy = np.maximum(hi-lo+1, 0).T
    counts = dx*dy
    # Bound temporary arrays even where a large triangle fills the viewport.
    ends = np.cumsum(counts)
    idx = np.zeros(H*W, dtype=np.int32)
    inv = np.zeros(H*W)
    globe = np.zeros(H*W, dtype=bool)
    for start in range(0, ends[-1], 350000):
        pos = np.arange(start, min(ends[-1], start+350000))
        face = np.searchsorted(ends, pos, side='right')
        off = pos - ends[face] + counts[face]
        x = lo[face, 0] + off % dx[face]
        y = lo[face, 1] + off // dx[face]
        b, u, v = barycentric(q, face, x, y)
        take = (u >= -1.e-10) & (v >= -1.e-10) & (b >= -1.e-10)
        pix = (y*W+x)[take]
        face = face[take]
        depth = b[take]*q[face, 0, 2] + u[take]*q[face, 1, 2] + v[take]*q[face, 2, 2]
        globe[pix[face >= split]] = True
        np.maximum.at(inv, pix, depth)
        win = depth == inv[pix]
        # For identical depths the later triangle wins. Eye triangles are last.
        winners = np.flatnonzero(win)
        if winners.size:
            hits = pix[winners]
            # Reverse to resolve exact ties deterministically in each batch.
            pixels, last = np.unique(hits[::-1], return_index=True)
            idx[pixels] = face[winners[-1-last]]
    return inv, idx, globe


def barycentric(q, face, x, y):
    a, b, c = q[face].transpose(1, 0, 2)
    b, c = b-a, c-a
    det = b[:, 0]*c[:, 1] - b[:, 1]*c[:, 0]
    det[abs(det) < 1.e-12] = np.nan
    i, j = x-a[:, 0], y-a[:, 1]
    u = (i*c[:, 1]-j*c[:, 0])/det
    v = (j*b[:, 0]-i*b[:, 1])/det
    return 1.-u-v, u, v


def unit(a):
    return a/np.maximum(np.linalg.norm(a, axis=-1, keepdims=True), 1.e-15)


def render(p, triangles, split, cam, zones):
    origin, basis, focal = cam
    local = (p-origin) @ basis.T
    require(local[:, 2].min() > 0, 'Mesh crosses the camera plane')
    projected = np.c_[PRINCIPAL+focal*local[:, :2]/local[:, 2:], 1./local[:, 2]]
    q = projected[triangles]
    inv, idx, coverage = raster(q, split)
    hit = np.flatnonzero(inv)
    face = idx[hit]
    x, y = hit % W, hit // W
    require(hit.size > 0, 'Nothing visible')
    # Convert axial depth to true range along a unit ray in model millimetres.
    ray = np.c_[(x-PRINCIPAL[0])/focal, (y-PRINCIPAL[1])/focal, np.ones(len(hit))]
    xyz = ray/inv[hit, None]
    distance = np.full(H*W, np.nan)
    distance[hit] = np.linalg.norm(xyz, axis=1)
    world = xyz @ basis + origin
    roi = np.zeros(H*W, dtype=bool)
    for centre, radius in zones:
        offset = world-centre
        roi[hit] |= ((offset[:, 2] > 0.) & (abs(offset[:, 1]) < 1.05*radius)
                     & (np.linalg.norm(offset, axis=1) < 1.65*radius))
    globe = idx >= split
    roi &= ~globe
    # Smooth clay shading from area-weighted vertex normals and perspective
    # corrected interpolation. This display pass has no effect on depth.
    a, b, c = local[triangles].transpose(1, 0, 2)
    normals = np.zeros_like(local)
    fn = np.cross(b-a, c-a)
    for ids in triangles.T:
        np.add.at(normals, ids, fn)
    bary = np.stack(barycentric(q, face, x, y), axis=1) * q[face, :, 2]
    n = unit(np.einsum('ij,ijk->ik', bary, unit(normals)[triangles[face]]))
    facing = np.sum(n*unit(ray), axis=1)
    n[facing > 0] *= -1.
    light = np.clip(n @ unit(np.array([-.45, -.74, -.54])), -.3, 1.)
    value = np.clip(106+105*light+33*abs(facing), 40, 245)
    rgb = np.full((H*W, 3), [30, 41, 56], dtype=np.uint8)
    rgb[hit] = value[:, None]*[.965, .98, 1.]
    counts = dict(globe_rays=int(coverage.sum()), globe_occluded=int((coverage & ~globe).sum()),
                  globe_exposed=int(globe.sum()), skin_roi=int(roi.sum()))
    require(counts['skin_roi'] > 100 and counts['globe_rays'] > 0, 'Camera misses the eye region')
    return distance, roi, globe, counts, Image.fromarray(rgb.reshape(H, W, 3))


def ray_check(p, triangles, cam, xy, expected):
    """Independent Moller-Trumbore query. Retain hidden layers at a peak."""
    origin, basis, focal = cam
    ray = unit(np.r_[(np.asarray(xy)-PRINCIPAL)/focal, 1.] @ basis)
    a, b, c = p[triangles].transpose(1, 0, 2)
    e, f = b-a, c-a
    h = np.cross(ray, f)
    def dot(u, v):
        return np.einsum('ij,ij->i', u, v)
    det = dot(e, h)
    det[abs(det) < 1.e-13] = np.nan
    r = origin-a
    t = np.cross(r, e)
    u, v = dot(r, h)/det, (t @ ray)/det
    d = dot(t, f)/det
    keep = (u >= -1.e-10) & (v >= -1.e-10) & (u+v <= 1.+1.e-10) & (d > 0.)
    hit = np.sort(d[keep])
    require(hit.size and abs(hit[0]-expected) < .00001, 'Peak depth verification failed')
    return dict(ranges_mm=hit[:5].tolist(), nearest_mm=(origin+ray*hit[0]).tolist())


def measure(value, reference, parent):
    z, region, eye, counts, clay = value
    z0, mask = reference[:2]
    both = mask & np.isfinite(z)
    ids = np.flatnonzero(both)
    require(ids.size > 0, 'Missing comparison region')
    delta = z0[ids]-z[ids]
    mag = np.abs(delta)
    i = int(mag.argmax())
    j = int(ids[i])
    paired = both & np.isfinite(parent[0])
    m = dict(counts, rays=int(ids.size), missing=int((mask & ~both).sum()),
             hits_outside_zone=int((both & ~region & ~eye).sum()),
             exposed_in_mask=int(eye[ids].sum()), signed_mean=float(delta.mean()),
             mae=float(mag.mean()), p95=float(np.percentile(mag, 95)), peak=float(mag[i]),
             peak_signed=float(delta[i]), peak_xy=[j % W, j // W],
             min_signed=float(delta.min()), max_signed=float(delta.max()),
             paired_parent_rays=int(paired.sum()),
             mae_vs_parent=float(np.abs(z[paired]-parent[0][paired]).mean()) if paired.any() else None)
    # Signed colour scale saturates at 1 mm. Preserve missing and exposed samples.
    t = np.minimum(1., mag)[:, None]**.72
    ink = np.where(delta[:, None] > 0, [69, 235, 210], [255, 166, 74])
    pixels = np.array(clay).reshape(-1, 3)
    pixels[:] = pixels*.13 + [6, 13, 22]
    pixels[ids] = (1-t)*[57, 72, 97] + t*ink
    pixels[mask & ~both] = [252, 70, 137]
    pixels[eye] = [251, 245, 103]
    return m, Image.fromarray(pixels.reshape(H, W, 3))


def sheet(path, labels, cells, font):
    # The displayed crops use fixed windows per camera. All measurements use
    # the original full-resolution image and the same reference mask per view.
    cols = 534
    cw, ch = 514, 236
    h0, stride = 170, 571
    image = Image.new('RGB', (cols*3+20, h0+ch+42+(len(labels)-1)*stride+40), '#101b2a')
    draw = ImageDraw.Draw(image)
    def text(x, y, en, zh, size=19, colour='#eff4fb'):
        face = ImageFont.truetype(str(font), size) if font else ImageFont.load_default(size=size)
        draw.text((x, y), zh if font else en, font=face, fill=colour, anchor='lt')
    text(22, 20, 'Closed lids    /    First surface along a camera ray',
         '闭眼白模    /    沿相机视线的首个表面', 33)
    text(22, 73, 'Fixed perspective views    |    Reference surface V09B    |    Model mm',
         '固定透视机位    ·    对照 V09B 可见眼周表面    ·    单位为模型毫米', 20, '#b5c7df')
    for x, en, zh, colour in ((902, '+1 closer', '+1 靠前', '#45ebd2'),
                               (1055, '0 same', '0 相同', '#adbfd8'),
                               (1180, '-1 farther', '−1 靠后', '#ffa64a'),
                               (1325, 'globe', '露球', '#fbf567'),
                               (1440, 'missing', '缺失', '#fc4689')):
        text(x, 73, en, zh, 20, colour)
    for k, yaw in enumerate(ANGLES):
        x = 20+k*cols
        title = ('Front', 'Oblique', 'Near profile')[k]
        zh = ('正面', '斜面', '近侧面')[k]
        rays = cells['V09B', yaw][0]['rays']
        text(x, 119, f'{yaw}°   {title}    /    {rays:,} rays',
             f'{yaw}°   {zh}    /    {rays:,} 条视线', 22)
        box = (0, 68, 1280, 656) if yaw == 0 else (134, 140, 1274, 664)
        for i, label in enumerate(labels):
            y = h0 if not i else h0+ch+42+(i-1)*stride
            stats, clay, delta = cells[label, yaw]
            def put(img, top):
                crop = img.crop(box).resize((cw, ch), Image.Resampling.LANCZOS)
                image.paste(crop, (x, top))
            put(clay, y)
            draw.rounded_rectangle((x+7, y+7, x+28+draw.textlength(
                label, font=ImageFont.load_default(size=19)), y+36), 5, fill='#18283d')
            draw.text((x+16, y+12), label, font=ImageFont.load_default(size=19),
                      fill='#f2f6ff', anchor='lt')
            if not i:
                continue
            put(delta, y+ch+5)
            # Highlight the extremum using the same pixel-centre convention.
            px, py = stats['peak_xy']
            u = x+(px+.5-box[0])*cw/(box[2]-box[0])-.5
            v = y+ch+5+(py+.5-box[1])*ch/(box[3]-box[1])-.5
            if stats['peak'] > 0. and x+6 < u < x+cw-6 and y+ch+11 < v < y+2*ch-1:
                draw.ellipse((u-6, v-6, u+6, v+6), outline='#ffffff', width=2)
            start = y+ch*2+16
            m, p, mx = stats['mae'], stats['p95'], stats['peak']
            text(x, start, f'MAE {m:.4f}    P95 {p:.4f}    Max {mx:.3f}',
                 f'均差 {m:.4f}    P95 {p:.4f}    最大 {mx:.3f}', 19)
            xy = tuple(stats['peak_xy'])
            vis = stats['globe_exposed']
            text(x, start+31, f'Peak pixel {xy}     Visible globe pixels {vis}',
                 f'峰值像素 {xy}    全图眼球外露 {vis} 像素', 17, '#afc2dc')
    text(22, image.height-42, 'Same-source geometry. Rings mark peaks, which can reflect occlusion changes. Colours saturate at ±1 mm.',
         '同源网格的虚拟视角。白圈标记峰值，遮挡切换可能产生较大差值。色阶在 ±1 毫米处饱和，统计保留完整数值。', 18, '#b5c7df')
    image.save(path)


def run(args):
    require(not args.out.exists(), 'Use a new output folder')
    base = mesh(args.v09)
    meshes = {'V09B': base, 'V13': mesh(args.v13)}
    parents = {name: name for name in meshes}
    for label, parent, path in args.trial:
        require(parent in meshes, 'Unknown parent')
        require(label not in meshes and re.fullmatch(r'[a-zA-Z0-9._-]{1,22}', label),
                'Use a unique short trial label')
        meshes[label] = mesh(path)
        parents[label] = parent
    head = int(base['counts'][0])
    for a in meshes.values():
        require(all(np.array_equal(a[k], base[k]) for k in ('frame', 'counts', 'extra', 'q')),
                'Frame or topology mismatch')
        require(np.array_equal(a['world_mm'][head:], base['world_mm'][head:]),
                'Globe vertices moved')
    eyes = np.split(base['world_mm'], np.cumsum(base['counts'])[:-1])[1:]
    zones = []
    for eye in sorted(eyes, key=lambda p: p[:, 0].mean()):
        centre = eye.mean(axis=0)
        zones.append((centre, np.median(np.linalg.norm(eye-centre, axis=1))))
    require(zones[0][0][0] < 0 < zones[1][0][0], 'Expected an eye on each side')
    q = base['q']
    faces = np.vstack((q[:, [0, 1, 2]], q[:, [0, 2, 3]], base['extra']))
    report = dict(
        scope='Same lineage. Reprojected virtual cameras, not independent identity evidence.',
        frame=int(base['frame']), width=W, height=H, pixel_origin='top left pixel centre',
        metric='Reference range minus trial range along a unit ray in model mm. Positive is closer.',
        region='V09B first-hit skin in front of globe centre, within 1.65 median radii and '
               '1.05 radii vertically. Both eyes at 0 degrees, positive X globe at other angles.',
        visibility='globe_rays counts pixels with any eye intersection before depth testing. '
                   'globe_exposed counts eye-first hits across the full image. hits_outside_zone '
                   'counts matched rays on skin beyond the crop volume. Occlusion switches '
                   'remain in the depth statistics. Unmatched rays are reported separately.',
        peak_ray='Pixel of maximum absolute difference. Independent ray check shows up to five '
                 'intersections ordered by distance and the first hit in world coordinates.',
        cameras={}, meshes={name: dict(parent=parents[name], views={}) for name in meshes})
    cells = {}
    for yaw in ANGLES:
        cam = camera(yaw)
        report['cameras'][yaw] = dict(origin_mm=cam[0].tolist(), axes=cam[1].tolist(),
                                     focal_px=cam[2], principal_px=PRINCIPAL.tolist())
        seen = {}
        for name, a in meshes.items():
            value = render(a['world_mm'], faces, len(q)*2, cam, zones[1:] if yaw else zones)
            seen[name] = value
            stats, diff = measure(value, seen['V09B'], seen[parents[name]])
            if name != 'V09B':
                xy = stats['peak_xy']
                pix = xy[1]*W+xy[0]
                stats['peak_ray'] = {
                    key: ray_check(meshes[key]['world_mm'], faces, cam, xy, seen[key][0][pix])
                    for key in ('V09B', name)
                }
            cells[name, yaw] = (stats, value[-1], diff)
            report['meshes'][name]['views'][yaw] = stats
            print(name, yaw, 'rays', stats['rays'], 'MAE P95 max',
                  *(round(stats[k], 6) for k in ('mae', 'p95', 'peak')),
                  'visible globe', stats['globe_exposed'], flush=True)
    args.out.mkdir(parents=True, exist_ok=False)
    sheet(args.out/'perspective.png', list(meshes), cells, args.font)
    (args.out/'perspective.json').write_text(
        json.dumps(report, indent=2, allow_nan=False), encoding='utf-8')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('v09', 'v13', 'out'):
        cli.add_argument(key, type=Path)
    cli.add_argument('--trial', nargs=3, action='append', default=[], metavar=('LABEL', 'PARENT', 'MESH'))
    cli.add_argument('--font', type=Path, help='Chinese font for the diagnostic sheet')
    run(cli.parse_args())
