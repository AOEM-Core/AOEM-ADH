"""Static F09, six fixed diagnostic cameras. No geometry fitting or file edits.

Run with V09B, baseline and candidate NPZs in the same model frame and topology.
The images compare related geometry, not independent photographs.
"""
import argparse
import json
from pathlib import Path
import re
import sys

import numpy as np
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'v73/studio'))
from historical_views import W, H, PRINCIPAL, barycentric, mesh, raster, ray_check, require, unit


# Yaw follows the archived cameras. Elevation denotes the camera, not the gaze.
VIEWS = ((-90, 0), (90, 0), (-58, 21), (58, 21), (-58, -24), (58, -24))
DISTANCE, WIDTH = 550., 64.


def camera(yaw, elevation, centre):
    a, b = np.radians([yaw, elevation])
    right = np.array([np.cos(a), 0., -np.sin(a)])
    forward = -np.array([np.sin(a)*np.cos(b), np.sin(b), np.cos(a)*np.cos(b)])
    axes = np.stack([right, np.cross(forward, right), forward])
    target = centre + [0., 0., 10.]
    return target - DISTANCE*forward, axes, W*DISTANCE/WIDTH


def capture(p, faces, split, cam, zone):
    origin, basis, focal = cam
    v = (p-origin) @ basis.T
    require(v[:, 2].min() > 0, 'Mesh crosses the camera')
    xy = PRINCIPAL + focal*v[:, :2]/v[:, 2:]
    tri = np.c_[xy, 1./v[:, 2]][faces]
    inv, ids, coverage = raster(tri, split)
    pixel = np.flatnonzero(inv)
    selected = ids[pixel]
    x, y = pixel % W, pixel // W
    weights = np.stack(barycentric(tri, selected, x, y), axis=1)
    weights *= tri[selected, :, 2] / inv[pixel, None]
    xyz = np.einsum('ij,ijk->ik', weights, v[faces[selected]])
    distance = np.full(W*H, np.nan)
    distance[pixel] = np.linalg.norm(xyz, axis=1)
    centre, radius = zone
    d = xyz @ basis + (origin-centre)
    eye = ids >= split
    mask = np.zeros(W*H, dtype=bool)
    mask[pixel] = ((d[:, 2] > 0) & (abs(d[:, 1]) < 1.05*radius)
                   & (np.linalg.norm(d, axis=1) < 1.65*radius) & ~eye[pixel])
    require(mask.sum() > 100 and coverage.any(), 'Camera misses the eye')
    # Geometric face normals for measurements, area-weighted normals for display.
    a, b, c = v[faces].transpose(1, 0, 2)
    area = np.cross(b-a, c-a)
    normals = np.zeros_like(v)
    for col in faces.T:
        np.add.at(normals, col, area)
    vn = unit(normals)
    n = unit(np.einsum('ij,ijk->ik', weights, vn[faces[selected]]))
    face_normal = unit(area)
    require(np.linalg.norm(face_normal[selected], axis=1).min() > .999, 'Degenerate visible face')
    facing = (n*unit(xyz)).sum(axis=1)
    n[facing > 0] *= -1.
    bright = np.clip(110+105*np.clip(n @ unit(np.array([-.4, -.68, -.61])), -.3, 1.)
                     + 30*abs(facing), 40, 245)
    rgb = np.full((H*W, 3), [30, 41, 56], dtype=np.uint8)
    rgb[pixel] = bright[:, None]*[.965, .98, 1.]
    clay = Image.fromarray(rgb.reshape(H, W, 3))
    counts = dict(eye_rays=int(coverage.sum()), exposed=int(eye.sum()), roi=int(mask.sum()))
    return dict(z=distance, mask=mask, globe=eye, counts=counts, clay=clay,
                face=ids, normals=face_normal, p=p)


def trace(cam, faces, pixel, ref, trial):
    """Verify both peak hits. Trace each corresponding surface point in the other mesh."""
    xy = [int(pixel % W), int(pixel // W)]
    details = dict(xy=xy)
    origin, basis, focal = cam
    for name, a, b in (('reference', ref, trial), ('tested', trial, ref)):
        hit = ray_check(a['p'], faces, cam, xy, a['z'][pixel])
        index = a['face'][pixel]
        tri = faces[index]
        s, t, u = a['p'][tri]
        i, j = np.linalg.lstsq(np.stack([t-s, u-s], 1), hit['nearest_mm']-s, rcond=None)[0]
        require(min(i, j, 1.-i-j) > -1.e-5, 'Peak lies outside its triangle')
        xyz = np.array([1.-i-j, i, j]) @ b['p'][tri]
        local = (xyz-origin) @ basis.T
        other = PRINCIPAL+focal*local[:2]/local[2]
        # The projected material point may be between sample centres. Test the
        # exact ray against all triangles instead of consulting a rounded pixel.
        ray = unit(xyz-origin)
        v0, v1, v2 = b['p'][faces].transpose(1, 0, 2)
        e, f = v1-v0, v2-v0
        h = np.cross(ray, f)
        dot = lambda x, y: np.einsum('ij,ij->i', x, y)
        det = dot(e, h)
        det[abs(det) < 1.e-13] = np.nan
        r = origin-v0
        k = np.cross(r, e)
        uu, vv, length = dot(r, h)/det, (k @ ray)/det, dot(k, f)/det
        visible = ((uu >= -1.e-9) & (vv >= -1.e-9) & (uu+vv <= 1.+1.e-9) & (length > 0))
        require(visible.any(), 'Cannot trace corresponding point')
        separation = np.linalg.norm(xyz-origin)-length[visible].min()
        require(separation >= -1.e-6, 'Invalid corresponding ray depth')
        hit.update(triangle=int(index), other_pixel=other.tolist(),
                   behind_first_mm=max(0., float(separation)), occluded_in_other=bool(separation > .001))
        details[name] = hit
    return details


def error_stats(values):
    return dict(mean=float(values.mean()), p95=float(np.percentile(values, 95)),
                peak=float(values.max()))


def evaluate(cam, faces, ref, trial):
    match = ref['mask'] & np.isfinite(trial['z'])
    valid = match & ~trial['globe']
    require(valid.any(), 'No matched skin pixels')
    delta = ref['z'][match]-trial['z'][match]
    n0, n1 = (m['normals'][m['face'][valid]] for m in (ref, trial))
    angle = np.degrees(np.arctan2(np.linalg.norm(np.cross(n0, n1), axis=1), (n0*n1).sum(1)))
    peak = np.flatnonzero(match)[abs(delta).argmax()]
    metrics = dict(trial['counts'], matched=int(match.sum()), skin_pairs=int(valid.sum()),
                   outside_zone=int((valid & ~trial['mask']).sum()), missing=int((ref['mask'] & ~match).sum()),
                   depth_mm=error_stats(abs(delta)), normal_deg=error_stats(angle),
                   signed_peak_mm=float(ref['z'][peak]-trial['z'][peak]),
                   peak_ray=trace(cam, faces, peak, ref, trial))
    def paint(mask, intensity, colour):
        pixels = np.array(trial['clay']).reshape(-1, 3)
        pixels[:] = pixels*.12 + [6, 13, 22]
        t = np.clip(intensity, 0., 1.)[:, None]**.72
        pixels[mask] = (1.-t)*[46, 61, 83] + t*colour
        pixels[ref['mask'] & ~match] = [252, 70, 137]
        pixels[trial['globe']] = [251, 245, 103]
        return Image.fromarray(pixels.reshape(H, W, 3))
    depth = paint(match, abs(delta)/2., np.where(delta[:, None] > 0, [69, 235, 210], [255, 166, 74]))
    normals = paint(valid, angle/25., np.array([209, 166, 255]))
    return metrics, depth, normals



def sheet(path, cells, font, label, previous):
    w, h, gap = 374, 201, 10
    width, stride = 5*(w+gap)+32, h+84
    out = Image.new('RGB', (width, 172+stride*len(cells)+64), '#0e1927')
    draw = ImageDraw.Draw(out)
    fonts = {s: ImageFont.truetype(str(font), s) for s in (17, 19, 21, 32)}

    def text(x, y, value, size=17, colour='#f2f6fc'):
        draw.text((x, y), value, font=fonts[size], fill=colour, anchor='lt')

    text(21, 22, '闭眼白模   /   六个固定透视机位', 32)
    text(21, 76, '每行对照同一视线首先触及的表面。下方数字为旧版 → 候选，深度以模型毫米计，法线以度计。', 19, '#b3cadf')
    text(981, 33, '向相机靠近  +2', 19, '#45ebd2')
    text(1150, 33, '远离相机  −2', 19, '#ffa64a')
    text(1304, 33, '法线差  25°', 19, '#d1a6ff')
    text(1450, 33, '眼球外露', 19, '#fbf567')
    text(1562, 33, '缺失', 19, '#fc4689')
    text(1645, 33, '○  深度差峰值', 19)
    text(981, 76, '色阶在图例处饱和。统计保留极值，遮挡变化也可能产生峰值。', 19, '#b3cadf')
    xx = [21+j*(w+gap) for j in range(5)]
    for x, title in zip(xx, ('V09B   参考', previous+'   旧版', label+'   候选', '候选相对 V09B   /   深度差', '候选相对 V09B   /   面法线夹角')):
        text(x, 126, title, 21)
    for i, (angles, panels, old, new) in enumerate(cells):
        y = 166+i*stride
        for x, panel in zip(xx, panels):
            out.paste(panel.resize((w, h), Image.Resampling.LANCZOS), (x, y))
        if new['depth_mm']['peak'] > 1.e-8:
            u, v = new['peak_ray']['xy']
            x, yy = xx[3]+(u+.5)*w/W, y+(v+.5)*h/H
            draw.ellipse((x-6, yy-6, x+6, yy+6), outline='white', width=2)
        yaw, elev = angles
        a = ('负 X' if yaw < 0 else '正 X')+f'   {abs(yaw)}°  ·  '
        a += '平视' if not elev else ('俯视' if elev > 0 else '仰视')+f' {abs(elev)}°'
        y += h+12
        text(xx[0], y, a, 19)
        text(xx[0], y+28, f"参考眼周  {old['matched']+old['missing']:,}  条视线", colour='#b3cadf')
        for x, m in zip(xx[1:3], (old, new)):
            text(x, y, f"露球  {m['exposed']} px     缺失  {m['missing']} px")
            text(x, y+28, f"深度差峰值  {m['signed_peak_mm']:+.3f} mm", colour='#b3cadf')
        for x, k in zip(xx[3:], ('depth_mm', 'normal_deg')):
            for offset, key, name in ((0, 'mean', '平均绝对差'), (28, 'p95', '第 95 百分位')):
                text(x, y+offset, f"{name}   {old[k][key]:.3f}  →  {new[k][key]:.3f}",
                     colour='#b3cadf' if offset else '#f2f6fc')
    text(21, out.height-49, '同源三维网格的虚拟视角，仅供几何检查。没有使用独立照片。正负 X 对应正面画面右侧和左侧。面法线按照可见三角面的顶点顺序计算。', 19, '#b3cadf')
    out.save(path)


def main(args):
    require(not args.out.exists(), 'Use a new output directory')
    require(all(re.fullmatch(r'[A-Za-z0-9._-]{1,16}', name)
                for name in (args.label, args.previous_label)), 'Use short version labels')
    models = [mesh(p) for p in (args.reference, args.previous, args.candidate)]
    ref = models[0]
    n = ref['counts'][0]
    require(int(ref['frame']) == 9, 'Expected F09')
    for other in models[1:]:
        require(all(np.array_equal(ref[k], other[k]) for k in ('counts', 'frame', 'extra', 'q')),
                'Pose or topology mismatch')
        require(np.array_equal(ref['world_mm'][n:], other['world_mm'][n:]), 'Different eye coordinates')
    q = ref['q']
    faces = np.vstack([q[:, [0, 1, 2]], q[:, [0, 2, 3]], ref['extra']])
    eyes = np.split(ref['world_mm'], np.cumsum(ref['counts'])[:-1])[1:]
    zones = {}
    for eye in eyes:
        centre = eye.mean(axis=0)
        zones[np.sign(centre[0])] = centre, np.median(np.linalg.norm(eye-centre, axis=1))
    require(set(zones) == {-1, 1}, 'Expected one eye per side')
    report = dict(scope='Related meshes. Virtual views only, no independent photographs.',
                  labels=['V09B', args.previous_label, args.label], frame=9, width=W, height=H,
                  pixel_origin='top left pixel centre', principal=PRINCIPAL.tolist(),
                  metric='First-hit distance along each ray. Positive means trial closer. '
                         'Depth statistics use absolute differences with every finite match, '
                         'including changes of visibility. Missing rays counted separately.',
                  normal='Angle between oriented geometric triangle normals at matching '
                         'visible skin pixels. Smoothed normals only used for white shading.',
                  mask='Fixed V09B visible skin. In front of near eye centre, within 1.65 '
                       'median globe radii and 1.05 vertically. Eye exposure uses full frame.',
                  peak='At maximum depth error, ray check reports up to five intersections. '
                       'For each nearest point, trace corresponding barycentric point on the other mesh. '
                       'Occluded if behind first surface by over 0.001 mm. Mesh reparameterization '
                       'can change correspondence. This test alone cannot explain peak error.',
                  views=[])
    cells = []
    for yaw, elevation in VIEWS:
        zone = zones[np.sign(yaw)]
        cam = camera(yaw, elevation, zone[0])
        frame = dict(yaw=yaw, elevation=elevation, origin_mm=cam[0].tolist(),
                     basis=cam[1].tolist(), focal_px=cam[2])
        base = capture(ref['world_mm'], faces, len(q)*2, cam, zone)
        frame['reference'] = base['counts']
        panels = [base['clay']]
        for name, model in zip(('previous', 'candidate'), models[1:]):
            trial = capture(model['world_mm'], faces, len(q)*2, cam, zone)
            m, depth, normals = evaluate(cam, faces, base, trial)
            frame[name] = m
            panels.append(trial['clay'])
            print(yaw, elevation, name, 'depth / normal / exposed',
                  round(m['depth_mm']['mean'], 5), round(m['normal_deg']['mean'], 4),
                  m['exposed'], flush=True)
        cells.append(((yaw, elevation), panels+[depth, normals], frame['previous'], frame['candidate']))
        report['views'].append(frame)
    args.out.mkdir(parents=True, exist_ok=False)
    sheet(args.out/'oblique.png', cells, args.font, args.label, args.previous_label)
    (args.out/'oblique.json').write_text(json.dumps(report, indent=2, allow_nan=False), encoding='utf-8')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('reference', 'previous', 'candidate', 'out'):
        parser.add_argument(key, type=Path)
    parser.add_argument('--font', type=Path, required=True, help='Chinese font')
    parser.add_argument('--label', default='74')
    parser.add_argument('--previous-label', required=True)
    main(parser.parse_args())
