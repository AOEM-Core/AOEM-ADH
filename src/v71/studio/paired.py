"""Compare identical directed cage segments in a common normalized eye window."""
from pathlib import Path
import sys, csv
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from directions import sample


def paired(source, trial, photo, output):
    ref = sample(photo)
    with np.load(source) as a, np.load(trial) as b:
        for key in ('q', 'extra', 'cage', 'counts'):
            if not np.array_equal(a[key], b[key]):
                raise ValueError('Topology mismatch')
        charts = b['charts']
        coords = np.stack([m['world_mm'][charts, :2] for m in (a,b)])
        if not np.array_equal(coords[0,:,0],coords[1,:,0]):
            raise ValueError('Moved rim')
        paths = {tuple(sorted(e)) for e in a['cage'].tolist()}
    coords[...,0] *= np.sign(coords[:,:,:,36:37,0][:,:,:1])
    origin = coords[:,:,0,36].copy()
    origin[:,:,0] = coords[:,:,0,11,0]
    span = coords[:,:,0,64,0] - origin[:,:,0]
    coords = (coords-origin[:,:,None,None,:])/span[:,:,None,None,None]
    with output.open('x',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['family','region','same_segments','before_deg','after_deg','improved_pct'])
        for family,axis in enumerate((-2,-3)):
            name = ('row','column')[family]
            idx = charts[:,::4,:] if not family else charts[:,:,::4]
            ids = np.moveaxis(idx,axis+1,-1)
            for u,v in zip(ids[...,:-1].flat, ids[...,1:].flat):
                if tuple(sorted((u,v))) not in paths:
                    raise ValueError('Off-cage edge')
            p = coords[:,:,::4] if not family else coords[:,:,:,::4]
            p = np.moveaxis(p,axis,-2)
            tangent = np.diff(p,axis=-2)
            mid = (p[...,:-1,:]+p[...,1:,:])*.5
            x,y = mid[...,0],mid[...,1]
            angle = np.arctan2(tangent[...,1-family],tangent[...,family])
            field = RegularGridInterpolator(([.16,.30,.46,.60],[.15,.32,.50,.68,.85]),ref[family])
            target = np.arctan(field((y.clip(.16,.60),x.clip(.15,.85))))
            err = np.degrees(abs((angle-target+np.pi/2)%np.pi-np.pi/2))
            keep = ((x>=.12)&(x<=.88)&(y>=.105)&(y<=.65)).all(axis=0)
            for region,mask in [('all',keep),('outer',keep & (x>.64).all(axis=0))]:
                old,new = err[:,mask]
                if not len(old): raise ValueError('Empty support')
                result = [name,region,len(old),round(old.mean().item(),3),round(new.mean().item(),3),
                          round(100*(new<old).mean().item(),2)]
                print(*result)
                writer.writerow(result)


if __name__ == '__main__':
    paired(*map(Path,sys.argv[1:]))
