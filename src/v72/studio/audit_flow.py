"""Matched projected directions and intrinsic smoothness along actual edge chains."""
import sys
import csv
from pathlib import Path
import numpy as np
from lower import X,Y,local,sample


def stats(val):
    return [round(float(f),4) for f in (val.mean(),np.percentile(val,95),val.max())]


def audit(source,trial,photo,config,out):
    with np.load(source) as a, np.load(trial) as b:
        for key in ('q','extra','cage','counts'):
            if not np.array_equal(a[key],b[key]):
                raise ValueError('Inconsistent topology')
        upper,lower,contacts = b['charts'],b['lower'],b['contact']
        edge_set = {tuple(sorted(e)) for e in a['cage'].tolist()}
        xyz = np.stack([a['world_mm'],b['world_mm']])
    keep = np.unique(np.r_[upper[:,0].ravel(),lower[:,0].ravel(),contacts.ravel()])
    if not np.array_equal(xyz[0,keep],xyz[1,keep]):
        raise ValueError('Outer or contact edge moved')
    print('locked rim/contacts',len(keep))
    field = sample(photo,config)
    rows = []
    for family,label in enumerate(('row','column')):
        vals = []
        for m,t in zip(lower,upper):
            # The patch frame is fixed to the upper edge in both versions.
            P,span = local(xyz[:,m],xyz[0,t[0]])
            ix = m[::4] if not family else m[:,::4].T
            for u,v in zip(ix[:,:-1].flat,ix[:,1:].flat):
                if tuple(sorted((u,v))) not in edge_set:
                    raise ValueError('Off-cage segment')
            Q = P[:,::4] if not family else P[:,:,::4].transpose(0,2,1,3)
            tangents = np.diff(Q,axis=-2)
            actual = np.arctan2(tangents[...,1-family],tangents[...,family])
            mid = (Q[:,:,1:]+Q[:,:,:-1])*.5/span
            x,y = mid[...,0],-mid[...,1]
            angle = np.arctan(field[family]((y.clip(Y[0],Y[-1]),x.clip(X[0],X[-1]))))
            err = np.degrees(abs((actual-angle+np.pi/2)%np.pi-np.pi/2))
            both = ((x>=.12)&(x<=.88)&(y>=.075)&(y<=.55)).all(axis=0)
            for region,take in [('all',both),('inner',both&(x<.36).all(axis=0)),
                                ('center',both&((x>=.36)&(x<=.64)).all(axis=0)),
                                ('outer',both&(x>.64).all(axis=0))]:
                vals.append(('front_'+region,err[:,take]))
            norm = np.linalg.norm(tangents,axis=-1)
            direction = tangents/norm[...,None]
            dot = (direction[:,:,1:]*direction[:,:,:-1]).sum(axis=-1)
            turn = np.degrees(np.arccos(dot.clip(-1.,1.)))
            # Compare the full lower charts, also outside the image fitting window.
            vals.append(('turn3d',turn.reshape(2,-1)))
            vals.append(('spacing_ratio',np.exp(abs(np.diff(np.log(norm),axis=-1))).reshape(2,-1)))
        for key in dict(vals):
            old,new = np.hstack([v for k,v in vals if k==key])
            row = [label,key,old.size,*stats(old),*stats(new)]
            print(*row)
            rows.append(row)
    with Path(out).open('x',newline='') as f:
        w = csv.writer(f)
        w.writerow(['family','metric','n','before_avg','before_p95','before_max','after_avg','after_p95','after_max'])
        w.writerows(rows)


if __name__=='__main__':
    audit(*sys.argv[1:])
