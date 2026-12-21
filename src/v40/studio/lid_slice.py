"""Sagittal skin and globe cuts from actual guarded motion samples."""
from pathlib import Path
import numpy as np
import json,sys

def cut(v,f,x):
    t=v[f]
    a,b=t,np.roll(t,-1,axis=1)
    hit=(a[:,:,0]<x)!=(b[:,:,0]<x)
    a,b=a[hit],b[hit]
    return (a[:,1:]+(b-a)[:,1:]*((x-a[:,0])/(b[:,0]-a[:,0]))[:,None]).reshape(-1,2,2)

def gap(lines):
    # Vertical projection of front skin segments, clipped to a local depth slab.
    ranges=[]
    for (y,z),(h,w) in lines:
        if max(z,w)<-2: continue
        if min(z,w)<-2:
            at=y+(h-y)*(-2-z)/(w-z)
            if z<-2:y=at
            else:h=at
        ranges.append(sorted([float(y),float(h)]))
    merged=[]
    for a,b in sorted(ranges):
        if merged and a<=merged[-1][1]+1e-4:merged[-1][1]=max(b,merged[-1][1])
        else:merged.append([a,b])
    holes=[(b[0]-a[1],a[1],b[0]) for a,b in zip(merged,merged[1:]) if -18<a[1]<b[0]<18]
    return max(holes,default=(0,None,None))

def inspect(app):
    mask=np.fromfile(app/'regions.bin','u1',offset=32)
    faces=np.load(app/'fit.npz')['faces']
    samples=np.fromfile(app/'sweep.raw','<f4').reshape(24,11,len(mask),3)
    paths=json.loads((app/'registry.json').read_text())['points']
    loops=[[186,185,184,183,170,171,172,173,174,175],[186,182,181,180,179,178,177,201,176,175],list(range(197,189,-1))]
    frames=[]
    for index,v in enumerate([*samples[0],samples[11,0]]):
        sides=[]
        for side in [-1,1]:
            def pos(i):
                if side<0:i=int(paths[i]['mirror'].split('.')[-1])
                return paths[i]['packed']
            lines=[cut(v,faces[((mask[faces]&bit)>0).all(1)],side*45.01) for bit in (1,6)]
            width,low,high=gap(lines[0])
            def pack(l):
                ok=(abs(l[:,:,0])<32)&(abs(l[:,:,1])<35)
                return l[ok.any(1)].round(3).astype(float).round(3).tolist()
            sides.append(dict(skin=pack(lines[0]),eye=pack(lines[1]),opening=round(width,3),
                              lines=[v[[pos(i) for i in curve]].astype(float).round(3).tolist() for curve in loops]))
        frames.append(sides)
        print(index,[o['opening'] for o in sides])
    return frames

if __name__=='__main__':
    result=inspect(Path(sys.argv[1]))
    if len(sys.argv)>2:Path(sys.argv[2]).write_text(json.dumps(result,allow_nan=False))
