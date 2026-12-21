"""Estimate a small image-plane translation from every fifth contour scan line.
This is a diagnostic split, not independent evaluation on the calibrated views.
"""
import json,sys
from pathlib import Path
import numpy as np
from fit import axes,samples
cfg=json.loads(Path(sys.argv[1]).read_text())
mesh=np.load(sys.argv[2])
faces=mesh['faces']
v=mesh['after']
edges=np.unique(np.sort(np.stack([faces,np.roll(faces,1,1)],2).reshape(-1,2)),axis=0)
for key,view in cfg['views'].items():
    if not view.get('curve') or view.get('marks'):
        continue
    cam=view['camera']
    if not view['hold']:continue
    pos=v@axes(cam).T+cam[:2]
    targets=np.array(view['curve'])
    *_,e,s=samples(pos,edges,targets)
    take=(targets[:,0].astype(int)%5)==0
    A=np.column_stack((np.ones(len(s)),-s))
    d=np.zeros(2)
    for _ in range(8):
        w=np.minimum(1,2/np.maximum(np.abs(e+A@d),.01))*take
        d=np.linalg.solve(A.T@(w[:,None]*A)+np.eye(2)*2,-A.T@(w*e))
        d=np.clip(d,-5,5)
    cam[0]+=float(d[0])
    cam[1]+=float(d[1])
    *_,after,_=samples(v@axes(cam).T+cam[:2],edges,targets)
    print(key,'translation',d.round(2),'held rows',np.mean(abs(e[~take])),np.mean(abs(after[~take])))
    view['calibrationRows']=np.unique(targets[take,0]).tolist()
Path(sys.argv[3]).write_text(json.dumps(cfg))
