"""Measure the visible clay seam in a calibrated oblique view."""
import sys
import json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v74/studio'))
from front_arc import render, require, W, H
from arc import read_guides


def visible(p, faces, split, upper, lower):
    clay, scale, c, eye = render(p, faces, split, upper)
    x = np.linspace(upper[0,0],upper[-1,0],401)
    up = np.interp(x,*upper[np.argsort(upper[:,0]),:2].T)
    lo = np.interp(x,*lower[np.argsort(lower[:,0]),:2].T)
    col = np.rint((x-c[0])*scale+W/2).astype(int)
    yy = c[1]-(np.arange(H)-H/2)/scale
    window = (yy[:,None]>=np.minimum(up,lo)-.28)&(yy[:,None]<=np.maximum(up,lo)+.28)
    require(window.any(0).all(), 'Projection misses the lid strip')
    sample = np.where(window,clay[:,col],np.inf)
    raw = sample.argmin(0)
    # Dynamic programming on rendered intensities, no reference geometry.
    # Penalize vertical jumps between adjacent samples in projected units.
    width = int(np.ceil((x[1]-x[0])*scale*1.5))
    steps = np.arange(-width,width+1)
    penalty = 1.5*(steps/((x[1]-x[0])*scale))**2
    score = sample[:,0]
    back = np.zeros(sample.shape,dtype=np.int16)
    rows = np.arange(len(yy))
    for colid in range(1,len(x)):
        costs = np.pad(score,width,constant_values=np.inf)
        cost = np.lib.stride_tricks.sliding_window_view(costs,len(steps))+penalty
        choice = cost.argmin(1)
        back[:,colid] = steps[choice]
        score = sample[:,colid]+cost[rows,choice]
    require(np.isfinite(score).any(),'No connected intensity path')
    line = np.zeros(len(x),dtype=int)
    line[-1] = score.argmin()
    for i in range(len(x)-1,0,-1):
        line[i-1] = line[i]+back[line[i],i]
    ix = np.arange(len(col))
    edge = ~window[line-1,ix] | ~window[line+1,ix]
    return np.stack((x,yy[line]),1), dict(raw_y=yy[raw].tolist(),mm_per_sample=1./scale,
             window_edge_hits=int(edge.sum()), exposed_samples=int(eye[line,col].sum()),
             median_intensity=float(np.median(clay[line,col])))


def inspect(data,side,yaw,field,pitch):
    p=data['world_mm']
    q=data['q']
    j,=np.flatnonzero(side*p[data['charts'][:,0,36],0]>0)
    c,s=np.cos(yaw),np.sin(yaw)
    xyz=p@np.array([[side*c,0.,side*s],[0.,1.,0.],[-s,0.,c]])
    cp,sp=np.cos(pitch),np.sin(pitch)
    xyz[:,1:]=xyz[:,1:]@np.array([[cp,sp],[-sp,cp]])
    faces=np.vstack([q[:,[0,1,2]],q[:,[0,2,3]],data['extra']])
    up=xyz[data['charts'][j,0]]
    lo=xyz[data['lower'][j,0]]
    # Use the temporal branch only. The medial one is behind it.
    a=15+up[15:38,0].argmin()
    b=15+lo[15:38,0].argmin()
    top=up[a:65]
    bottom=lo[b:]
    if np.any(np.diff(top[:,0])<=0) or np.any(np.diff(bottom[:,0])<=0):
        raise ValueError('Projection reverses inside measured branch')
    track,stats=visible(xyz,faces,2*len(q),top,bottom)
    x,y=track.T
    u=(x-x[0])/np.ptp(x)
    sl=slice(32,369)
    i=np.arange(32,369,42)
    if x[i[0]]<bottom[0,0] or x[i[-1]]>bottom[-1,0]:
        raise ValueError('Insufficient lower rim overlap')
    ref=field(u)*np.ptp(x)
    raw=np.array(stats.pop('raw_y'))[sl]
    stats.update(raw_y_abs=raw.tolist(),tracked_y_abs=y[sl].tolist())
    stats['raw_trace']=((raw-raw.mean())/np.ptp(x)).tolist()
    stats['max_disagreement_mm']=float(np.max(abs(raw-y[sl])))
    stats['raw_jump_mm']=float(np.max(abs(np.diff(raw))))
    stats['tracked_jump_mm']=float(np.max(abs(np.diff(y[sl]))))
    diff=(y-ref)[sl]
    slope=np.degrees(np.arctan2(np.diff(y[i]),np.diff(x[i])))
    goal=np.degrees(np.arctan2(np.diff(ref[i]),np.diff(x[i])))
    stats.update(side=side,mae_mm=float(abs(diff-diff.mean()).mean()),
                 angles=slope.tolist(),target=goal.tolist(),
                 mae_deg=float(abs(slope-goal).mean()))
    stats.update(yaw=float(np.degrees(yaw)),pitch=float(np.degrees(pitch)),
                 start=int(a),stop=64,width=float(np.ptp(x)),
                 trace=((y[sl]-y[sl].mean())/np.ptp(x)).tolist(),
                 guide=((ref[sl]-ref[sl].mean())/np.ptp(x)).tolist())
    return stats


if __name__=='__main__':
    yaw,fields=read_guides(*map(Path,sys.argv[1:3]))
    with np.load(sys.argv[3],allow_pickle=False) as src:
        data=dict(src)
    with Path(sys.argv[4]).open('x',encoding='utf8') as out:
        for spec in sys.argv[5:]:
            a,b=np.radians([float(t) for t in spec.split(',')])
            for side in (-1,1):
                row=inspect(data,side,a,fields[0],b)
                out.write(json.dumps(row,allow_nan=False)+'\n')
                out.flush()
                print(spec,side,*(round(x,2) for x in (row['angles'][0],row['angles'][1],row['mae_deg'],row['mae_mm'])),row['window_edge_hits'],row['exposed_samples'],flush=True)


