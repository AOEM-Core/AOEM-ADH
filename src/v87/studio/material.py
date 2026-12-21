"""Compare projected material chords with intensity chords at fixed screen stations."""
import numpy as np
import sys,json
from pathlib import Path

def measure(d,r):
    p=d['world_mm']
    k=r['side']
    g=next(g for g in d['charts'] if k*p[g[0,36],0]>0)
    a,b=np.radians([r['yaw'],r['pitch']])
    c,s=np.cos(a),np.sin(a)
    pts=p[g[0,r['start']:65]]
    x=pts[:,0]*k*c-pts[:,2]*s
    y=pts[:,1]*np.cos(b)-(pts[:,0]*k*s+pts[:,2]*c)*np.sin(b)
    if not np.all(np.diff(x)>0) or abs(np.ptp(x)-r['width'])>1e-6: raise ValueError('Wrong branch')
    grid=np.linspace(x[0],x[-1],401)[32:369]
    edge=np.interp(grid,x,y)
    heights=edge[::42]
    slope=np.degrees(np.arctan2(np.diff(heights),np.diff(grid[::42])))
    return dict(trace=((edge-edge.mean())/r['width']).tolist(),guide=r['guide'],start=r['start'],yaw=r['yaw'],pitch=r['pitch'],side=k,angles=slope.tolist(),
                first=float(slope[0]),peak_jump=float(abs(np.diff(edge)).max()),
                tracked_first=r['angles'][0],target_first=r['target'][0],
                angle_mae=float(abs(slope-r['target']).mean()))

if __name__=='__main__':
    with np.load(sys.argv[1]) as data,Path(sys.argv[3]).open('x') as out:
        for line in Path(sys.argv[2]).read_text().splitlines():
            out.write(json.dumps(measure(data,json.loads(line)),allow_nan=False)+'\n')

