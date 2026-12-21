"""Check static closed-pose geometry against a shared-family historical mesh.

Inputs are trusted local v70-style snapshots in right, up, forward model mm.
Camera angles are fixed diagnostic projections, never independent source views.
Depth uses the frontmost surface at shared orthographic rays, not vertex travel.
"""
import argparse
import json
import re
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

ANGLES = (-67, -33, 33, 67)
N = 320
STEP = .125


def require(test, message):
    if not test:
        raise ValueError(message)


def stats(values):
    x = np.abs(values)
    return dict(n=x.size, mean=float(x.mean()), median=float(np.median(x)),
                p95=float(np.percentile(x, 95)), maximum=float(x.max()))


def extract(path):
    with np.load(path, allow_pickle=False) as f:
        a = {key:f[key] for key in ('world_mm','q','extra','cage','counts','frame')}
        xyz = a['world_mm']
        require(xyz.shape == (sum(a['counts']), 3) and len(a['counts']) == 3
                and np.isfinite(xyz).all(), 'Expected head and two eyes')
        require(np.allclose((xyz-f['tip'])/float(f['mm']) + f['origin'],
                            f['fit'], rtol=0., atol=2.e-5), 'Inconsistent display transform')
    return a


def check_pose(a, ix, cache, pose):
    # Historical archives can have a constant global translation.
    with np.load(cache, allow_pickle=False) as f:
        require(np.array_equal(f['ix'], ix), 'Pose indexing changed')
        delta = f['cache'][pose] - a['world_mm'][ix]
    translation = np.median(delta, axis=0)
    error = np.linalg.norm(delta-translation, axis=1)
    require(np.max(error) < .0001, 'Source mesh differs from the specified cached pose')
    return dict(cache_translation_mm=translation.tolist(), cache_error_mm=stats(error))


def raster(points, faces, start_eye, rotation, center):
    # Crop after transformation. Test every projected head and globe triangle
    # touching the crop to account for foreground occlusion at grazing angles.
    xyz = (points-center) @ rotation
    xyz[:,:2] = xyz[:,:2]/STEP + (N-1)*.5
    q = xyz[faces]
    lo = np.maximum(np.ceil(q[:,:,:2].min(axis=1)).astype(int),0)
    hi = np.minimum(np.floor(q[:,:,:2].max(axis=1)).astype(int),N-1)
    w,h = np.maximum(hi-lo+1,0).T
    size = w*h
    idx = np.repeat(np.arange(len(size)),size)
    j = np.arange(len(idx))-np.repeat(np.cumsum(size)-size,size)
    x = lo[idx,0] + j%w[idx]
    y = lo[idx,1] + j//w[idx]
    base,b,c = q[idx].transpose(1,0,2)
    b,c = b-base,c-base
    det = b[:,0]*c[:,1] - b[:,1]*c[:,0]
    det[np.abs(det)<1.e-12] = np.nan
    dx,dy = x-base[:,0], y-base[:,1]
    u = (dx*c[:,1]-dy*c[:,0])/det
    v = (dy*b[:,0]-dx*b[:,1])/det
    d = base[:,2] + u*b[:,2] + v*c[:,2]
    valid = (u >= -1.e-10) & (v >= -1.e-10) & (u+v <= 1+1.e-10)
    z = np.full((N,N),-np.inf)
    np.maximum.at(z, (y[valid],x[valid]), d[valid])
    sel = valid & (idx>=start_eye) & (z[y,x]==d)
    eye = np.zeros_like(z,dtype=bool)
    eye[y[sel],x[sel]] = True
    return z,eye


def paint(delta, mask, missing):
    # Cyan is toward the viewer. Amber is away. Saturate at 1 mm.
    t = np.clip(abs(delta),0,1)[...,None]
    col = np.where((delta>0)[...,None],[67,229,215],[255,170,76])
    field = (1-t)*[63,76,98]+t*col
    field[~mask] = [19,29,46]
    field[missing] = [245,73,123]
    return Image.fromarray(np.uint8(field))


def board(out, labels, plots):
    pad = 18
    w = N+pad
    h = N+74
    canvas = Image.new('RGB',(w*len(ANGLES)+pad,h*len(labels)+126),'#0c1423')
    g = ImageDraw.Draw(canvas)
    def title(x,y,t,size=18,color='#f0f5ff'):
        g.text((x,y),t,fill=color,font=ImageFont.load_default(size=size))
    title(pad,15,'Closed pose    /    Depth along fixed camera rays relative to V09B',24)
    title(pad,52,'Model mm    /    same lineage    /    eye region on the reference surface',16,'#bdcde5')
    title(736,52,'+1 closer',16,'#43e5d7')
    title(860,52,'0 unchanged',16,'#a7bbd1')
    title(1020,52,'-1 farther',16,'#ffaa4c')
    title(1160,52,'missing',16,'#f5497b')
    for i,label in enumerate(labels):
        for j,yaw in enumerate(ANGLES):
            x,y = pad+j*w,89+i*h
            plot,s = plots[label,yaw]
            title(x,y,f'{label}   /   {yaw:+d} deg',20)
            canvas.paste(plot,(x,y+31))
            title(x,y+N+37,'MAE %.4f      P95 %.4f mm' % (s['mean'],s['p95']),16,'#c1d1e6')
    title(pad,h*len(labels)+85,'Both virtual cameras and source geometry are shared-model diagnostics. Depth is clipped only for display.',16,'#bdcde5')
    canvas.save(out/'depth.png')


def run(args):
    a = extract(args.v09)
    b = extract(args.v13)
    with np.load(args.seal,allow_pickle=False) as f:
        ix = f['ix']
        hi,lo = ix[f['hi']],ix[f['lo']]
    require(hi.shape==lo.shape and hi.ndim==1 and hi.size>0 and
            len(np.unique(np.r_[hi,lo]))==2*hi.size and
            ix.min() >= 0 and ix.max() < a['counts'][0], 'Invalid seal indices')
    frame = int(a['frame'])
    pose = dict(json.loads(args.frames.read_text(encoding='utf-8-sig')))[frame]
    state = np.load(args.states,allow_pickle=False)['states'][pose]
    require(np.array_equal(state,[1,0,0]),'Expected full closure with forward gaze')
    meshes = {'V09B':a, 'V13':b}
    data = {k:check_pose(meshes[k], ix, path, pose)
            for k,path in [('V09B',args.cache09), ('V13',args.cache13)]}
    for label,parent,path in args.trial:
        require(re.fullmatch('[A-Za-z0-9._-]{1,18}',label) and label not in meshes,
                'Expected a short unique label')
        require(parent in ('V09B','V13'), 'Choose V09B or V13 as the parent')
        meshes[label] = extract(path)
        data[label] = {'parent':parent}
    points = {k:m['world_mm'] for k,m in meshes.items()}
    ref = points['V09B']
    n = a['counts'][0]
    for name,m in meshes.items():
        require(all(np.array_equal(m[k],a[k]) for k in ('q','extra','cage','counts','frame')),
                'Changed frame or topology')
        p = points[name]
        require(np.array_equal(ref[n:],p[n:]),'Eye geometry or pose changed')
        d = data[name]
        parent = points[d.get('parent',name)]
        d['contact_gap_mm'] = stats(np.linalg.norm(p[hi]-p[lo],axis=1))
        d['upper_contact_offset_vs_v09_mm'] = stats(np.linalg.norm(p[hi]-ref[hi],axis=1))
        d['contact_motion_vs_parent_mm'] = stats(np.linalg.norm((p-parent)[np.r_[hi,lo]],axis=1))
        d['locked_to_parent'] = bool(np.array_equal(p[np.r_[hi,lo]],parent[np.r_[hi,lo]]))
        d['views'] = {}
    # Render original order using the same 0-2 quad diagonal for every input.
    quad = a['q']
    tri = np.vstack([quad[:,[0,1,2]],quad[:,[0,2,3]],a['extra']])
    views = {}
    plots = {}
    for yaw in ANGLES:
        co,si = np.cos(np.radians(yaw)),np.sin(np.radians(yaw))
        rot = np.array([[co,0,-si],[0,-1,0],[si,0,co]])
        globe = ref[n:]
        globe = globe[globe[:,0]*yaw<0]
        c = globe.mean(axis=0)
        r = np.median(np.linalg.norm(globe-c,axis=1))
        center = c + [0,0,r]
        maps = {name:raster(p,tri,2*len(quad),rot,center) for name,p in points.items()}
        z0,eye0 = maps['V09B']
        y,x = (np.indices(z0.shape)-(N-1)*.5)*STEP
        v = np.stack([x,y,np.where(np.isfinite(z0),z0,0)],axis=-1) @ rot.T + center - c
        mask = (np.isfinite(z0) & ~eye0 & (v[...,2] > 0) &
                (np.linalg.norm(v,axis=-1)<1.65*r) & (abs(v[...,1])<1.05*r))
        require(mask.sum()>100,'Reference not visible')
        views[yaw] = dict(origin_mm=center.tolist(), skin_rays=int(mask.sum()))
        for name,(z,eye) in maps.items():
            ok = mask & np.isfinite(z)
            diff = np.zeros_like(z)
            diff[ok] = z[ok]-z0[ok]
            st = stats(diff[ok])
            d = data[name]
            pz = maps[d.get('parent',name)][0]
            both = ok & np.isfinite(pz)
            d['views'][yaw] = dict(abs_depth_error_mm=st, mean_signed_mm=float(diff[ok].mean()),
                missing=int((mask & ~ok).sum()),globe_visible=int(eye[ok].sum()),
                abs_depth_change_vs_parent_mm=stats(z[both]-pz[both]))
            if name!='V09B':
                plots[name,yaw] = (paint(diff,mask,mask & ~ok),st)
    result = dict(frame=frame, pose=pose, state=state.tolist(), pixel_mm=STEP,
                  cameras=views, meshes=data, scope='Shared model family, virtual diagnostic projections')
    args.output.mkdir(parents=True,exist_ok=False)
    board(args.output,list(meshes)[1:],plots)
    (args.output/'audit.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf-8')
    for label,d in data.items():
        print(label,'contact lock',d['locked_to_parent'],'MAE mm',
              [round(v['abs_depth_error_mm']['mean'],6) for v in d['views'].values()])
    require(all(d['locked_to_parent'] for d in data.values()), 'Candidate moved parent contacts')


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for k in ('v09','v13','seal','frames','states','cache09','cache13','output'):
        cli.add_argument(k,type=Path)
    cli.add_argument('--trial',nargs=3,action='append',default=[],metavar=('LABEL','PARENT','FILE'))
    run(cli.parse_args())
