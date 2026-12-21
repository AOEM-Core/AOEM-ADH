"""Neutral lip seam study after registered front and profile review."""
from pathlib import Path
import json, sys
import numpy as np

def ramp(x):
    t=np.clip(x,0,1)
    return t*t*(3-2*t)

def shift(v,mask,faces):
    x,y,z=v.T
    u=abs(x)
    # Same continuous displacement on both banks of the seam. Leave the
    # teeth, gums, tongue and posterior cavity outside the support.
    support=((mask&1)!=0)*ramp((z-5)/10)*ramp((49-u)/12)*ramp((-y-68)/11)*ramp((y+124)/12)
    def patch(a,b,c,d):
        return np.exp(-((u-a)/c)**2-((y+b)/d)**2)
    corners=patch(31,100,13,12)
    wings=patch(9,95,6,6)
    center=patch(0,95,4,5)
    edge=patch(7,81,5,4)
    lift=1.62*corners+.93*wings-.08*center+.45*edge
    # Profile views disagree at the upper lip. Restrict depth to the
    # outer surface and keep the wet line close to the input.
    depth=ramp((z-30)/5)*(-.52*patch(0,87,11,6)+.61*patch(0,101,12,5)+.58*edge)
    # Avoid displacing the recessed lower rim against the dentition.
    arch=z+.55*u
    support*=np.maximum(ramp((arch-36.6)/2.8),ramp((17-u)/5)*ramp((z-29.8)/3.4))
    return support[:,None]*np.column_stack([np.zeros_like(x),lift,depth])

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
    # Control actual surface gradients, including almost collinear rim triangles.
    # Edge-only smoothing can introduce a fold across their short altitude.
    f=faces[active[faces].any(axis=1)]
    a,b,c=v[f].transpose(1,0,2)
    normal=np.cross(b-a,c-a)
    grad=np.cross(normal[:,None,:],np.stack([c-b,a-c,b-a],axis=1))
    grad/=np.maximum(1e-12,(normal**2).sum(1))[:,None,None]
    G=coo_matrix((grad.transpose(0,2,1).ravel(),
                  (np.repeat(np.arange(3*len(f)),3),np.repeat(f,3,axis=0).ravel())),
                 shape=(3*len(f),len(v))).tocsr()[:,active]
    system=eye(active.sum(),format="csc")+.05*(L.T@L)+1.15*(G.T@G)
    delta[active]=spsolve(system,delta[active])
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
