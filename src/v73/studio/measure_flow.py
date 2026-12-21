"""Compare homologous segments and measured meridians on closed head meshes."""
from pathlib import Path
import sys
import json
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from refine import lower,samples
from section import intersect,at_height,measure


def compare(series,photo,config):
    fields=samples(photo,config)
    errors={}
    for j,key in enumerate(('charts','lower')):
        for axis in (1,0):
            table=fields[j,1-axis]
            ys=lower.Y if j else np.array([.16,.30,.46,.60])
            xs=lower.X
            f=RegularGridInterpolator((ys,xs),table)
            rows=[]
            for d in series:
                block=[]
                for mesh,up in zip(d[key],d['charts']):
                    p,w=lower.local(d['world_mm'][mesh],d['world_mm'][up[0]])
                    q=p[::4] if axis else p[:,::4]
                    a=np.diff(q,axis=axis)
                    mid=np.lib.stride_tricks.sliding_window_view(q,2,axis=axis).mean(-1)/w
                    x,y=mid[...,0],mid[...,1]*(-1 if j else 1)
                    target=np.arctan(f((y.clip(ys[0],ys[-1]),x.clip(xs[0],xs[-1]))))
                    angle=np.arctan2(a[...,axis],a[...,1-axis])
                    err=np.degrees(abs((target-angle+np.pi/2)%np.pi-np.pi/2))
                    use=(x>=.12)&(x<=.88)&(y>=(.075 if j else .105))&(y<=ys[-1])
                    block.append(np.where(use,err,np.nan))
                rows.append(np.stack(block))
            common=np.isfinite(rows).all(axis=0)
            errors[key+('_rows' if axis else '_columns')]=[
                dict(segments=int(common.sum()),mean_deg=float(err[common].mean()),
                     p95_deg=float(np.percentile(err[common],95))) for err in rows]
    return errors


def meridian(d):
    out={}
    xyz=d['world_mm']
    tris=d['q'][:,[0,1,2,0,2,3]].reshape(-1,3)
    for up,lo in zip(d['charts'],d['lower']):
        side=int(np.sign(xyz[up[0,36],0]))
        data=measure(d,side)[-1]
        c=np.array(data['center_xyz'])
        cuts={}
        for dx in (-4.,0.,4.,8.):
            plane=c[0]+side*dx
            lines=intersect(xyz,tris,plane)[0]
            lip=xyz[lo[0,12:64]]
            height=np.interp(plane*side,lip[:,0]*side,lip[:,1])
            dist=np.linspace(0.,20.,81)
            z=np.array([at_height(lines,height-h)[-1] for h in dist])
            cuts[str(dx)]=dict(drop_at_3=float(z[0]-z[12]),drop_at_8=float(z[0]-z[32]),
                         max_drop=float(z[0]-z.min()),height=float(height),z=z.tolist())
        radius=lambda ix:float(np.median(np.linalg.norm(xyz[ix]-c,axis=-1)))
        out[str(side)]=dict(globe_radius=data['posterior_r'],
               upper_reference=radius(up[:9,24:49]),upper_lip=radius(up[0,24:49]),
               lower_lip=radius(lo[0,24:49]),cuts=cuts)
    return out


if __name__=='__main__':
    before,after,photo,calibration,output=map(Path,sys.argv[1:6])
    with np.load(before) as a,np.load(after) as b:
        for key in ('q','cage','extra','charts','lower','contact','counts','frame'):
            if not np.array_equal(a[key],b[key]):
                raise ValueError('Comparison requires common topology')
        lock=np.r_[a['contact'].ravel(),a['charts'][:,:9].ravel(),np.unique(a['extra'])]
        if not np.array_equal(a['world_mm'][lock],b['world_mm'][lock]):
            raise ValueError('Expected an unchanged upper margin, contact and globes')
        result=dict(fitted_front=compare([dict(a),dict(b)],photo,calibration),
                    before=meridian(a),after=meridian(b),
                    units='model mm, section samples at 0.25 intervals down from the lower lip. Depth drop positive towards the back.')
    print(result['fitted_front'])
    for key in ('before','after'):
        for sign,item in result[key].items():
            print(key,sign,'upper ref, upper lip, lower lip',
                  *np.round([item[k] for k in ('upper_reference','upper_lip','lower_lip')],4))
            print('3,8,max',np.round([[v[k] for k in ('drop_at_3','drop_at_8','max_drop')]
                      for v in item['cuts'].values()],3))
    with output.open('x',encoding='utf-8') as f:
        json.dump(result,f,indent=2,allow_nan=False)
