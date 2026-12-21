"""Local depth-dependent tilt at the medial rim, static trial only."""
import sys
import numpy as np
from pathlib import Path
def tilt(d,left,right):
    p=d['world_mm']
    n=int(d['counts'][0])
    v=p.copy()
    for g in d['charts']:
        pivot=p[g[0,4]]
        x,y,z=(p[:n]-pivot).T
        slope=left if pivot[0]<0 else right
        w=np.exp(-((x/2.5)**2+(y/2)**2+(z/1.8)**2))
        v[:n,1]+=slope*z*w
    if not np.array_equal(v[d['contact'][0]],v[d['contact'][1]]):
        raise ValueError('contact mismatch')
    d['fit']+=(v-p)/d['mm']
    d['world_mm']=v
    print(abs(v-p).max())
if __name__=='__main__':
    with np.load(sys.argv[1],allow_pickle=False) as data:
        d=dict(data)
    tilt(d,*map(float,sys.argv[3:5]))
    with Path(sys.argv[2]).open('xb') as f:
        np.savez(f,**d)
