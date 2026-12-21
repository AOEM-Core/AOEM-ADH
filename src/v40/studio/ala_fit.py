"""Neutral alar contour study after registered front and profile review."""
from pathlib import Path
import json, sys
import numpy as np

def ramp(x):
    t=np.clip(x,0,1)
    return t*t*(3-2*t)

def shift(v,mask,faces):
    x,y,z=v.T
    u=abs(x)
    support=((mask==1)|(mask==0))*ramp((z-12)/14)*ramp((36-u)/9)*ramp((-y-40)/13)*ramp((y+78)/12)
    # Smooth displacement constraints on the rim, sill, lateral wall and tip.
    # Each row is a local sample position and a target offset in model units.
    from scipy.interpolate import RBFInterpolator
    samples=np.array([
        [23.6,-64,22, 0,3.32,-.18],
        [25,-57,24, 0,1.25,0],
        [18,-65,26, 0,-.67,.05],
        [15,-63,29, .18,-.1,.18],
        [17,-62,30, -.15,.43,.35],
        [17.5,-60,34.5, -.64,1.72,.28],
        [12,-57,37.5, .84,1.05,.05],
        [7,-57,37.6, .94,-1.83,0],
        [7,-60,32.6, .16,-.22,.04],
        [12,-61,29.6, .1,-.23,.06],
        [0,-64,33, 0,0,0],
        [0,-58,37, 0,-.25,0],
        [0,-46,44, 0,0,0],
        [19,-49,32, 0,0,0]])
    field=RBFInterpolator(samples[:,:3],samples[:,3:],kernel='gaussian',
                          epsilon=.17,smoothing=.035,degree=-1)
    d=np.zeros_like(v)
    active=support>0
    d[active]=field(np.column_stack([u,y,z])[active])
    d[:,0]*=np.sign(x)*ramp(u/6)
    return (support*ramp((u-2)/7))[:,None]*d

def main(old,out,scale):
    fit=np.load(old/'fit.npz')
    v=fit['after']
    mask=np.fromfile(old/'app/regions.bin','u1',offset=32)
    delta=scale*shift(v,mask,fit["faces"])
    from scipy.sparse import coo_matrix,eye
    from scipy.sparse.linalg import spsolve
    faces=fit['faces']
    i,j=faces.ravel(),np.roll(faces,-1,axis=1).ravel()
    active=np.linalg.norm(delta,axis=1)>0
    edge=np.flatnonzero(active[i]|active[j])
    i,j=i[edge],j[edge]
    k=np.arange(len(i))
    L=coo_matrix((np.tile([1.,-1.],len(i)),(np.repeat(k,2),np.stack([i,j],axis=1).ravel())),shape=(len(i),len(v))).tocsr()[:,active]
    delta[active]=spsolve(eye(active.sum(),format="csc")+.115*(L.T@L),delta[active])
    after=v+delta
    doc=json.loads((old/'app/Characters/candidate.ya14').read_text())
    assert [row[0] for row in doc['Offsets']]==list(range(len(v)))
    for row,d in zip(doc['Offsets'],after-v):
        row[1:]=(np.asarray(row[1:])+d).tolist()
    print('component range and affected vertices',delta.min(),delta.max(),np.count_nonzero(np.any(delta,axis=1)))
    np.savez(out/'fit.npz',before=fit['before'],after=after,source=v,faces=fit['faces'])
    (out/'Characters/candidate.ya14').write_text(json.dumps(doc))

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),float(sys.argv[3]))
