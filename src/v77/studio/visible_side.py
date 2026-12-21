"""Measure the visible clay seam in a calibrated oblique view."""
import sys
import json
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v74/studio'))
from front_arc import visible
from arc import read_guides


def inspect(data,side,yaw,field):
    p=data['world_mm']
    q=data['q']
    j,=np.flatnonzero(side*p[data['charts'][:,0,36],0]>0)
    c,s=np.cos(yaw),np.sin(yaw)
    xyz=p@np.array([[side*c,0.,side*s],[0.,1.,0.],[-s,0.,c]])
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
    diff=(y-ref)[sl]
    slope=np.degrees(np.arctan2(np.diff(y[i]),np.diff(x[i])))
    goal=np.degrees(np.arctan2(np.diff(ref[i]),np.diff(x[i])))
    stats.update(side=side,mae_mm=float(abs(diff-diff.mean()).mean()),
                 angles=slope.tolist(),target=goal.tolist(),
                 mae_deg=float(abs(slope-goal).mean()))
    return stats


if __name__=='__main__':
    yaw,fields=read_guides(*map(Path,sys.argv[1:3]))
    for path in sys.argv[3:]:
        with np.load(path,allow_pickle=False) as data:
            print(json.dumps([inspect(data,k,yaw,fields[0]) for k in (-1,1)]),flush=True)
