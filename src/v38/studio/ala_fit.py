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
    ala=np.exp(-((u-22)/8.2)**2-((y+61)/10)**2)
    col=np.exp(-((u-6)/5)**2-((y+59)/7)**2)
    sill=np.exp(-((u-11)/4.6)**2-((y+63)/4)**2)
    corner=np.exp(-((u-18)/4.8)**2-((y+60)/4.4)**2-((z-29)/5)**2)
    roll=np.exp(-((u-17)/6)**2-((y+56)/5)**2-((z-34)/4)**2)
    horizontal=np.sign(x)*ramp(u/6)*(1.85*col-.45*ala-2.3*corner-1.55*roll)
    vertical=-5.18*ala+.75*sill+.2*col+4.15*corner-.32*roll
    depth=2.05*ala-.52*sill+.68*roll
    return support[:,None]*np.stack((horizontal,vertical,depth),axis=1)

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
    delta[active]=spsolve(eye(active.sum(),format="csc")+.34*(L.T@L),delta[active])
    after=v+delta
    q=faces.reshape(-1,6)[:,[0,1,2,5]]
    i,j=q.ravel(),np.roll(q,-1,axis=1).ravel()
    degree=np.maximum(1,np.bincount(i,minlength=len(v)))
    x,y,z=v.T
    zone=active*np.exp(-((abs(x)-19)/4)**2-((y+61)/3.5)**2-((z-29)/4)**2)
    for _ in range(4):
        avg=np.stack([np.bincount(i,weights=h[j],minlength=len(v))/degree for h in after.T],axis=1)
        after+=.47*zone[:,None]*(avg-after)
    # Distribute the basal arc through the lateral alar pad.
    zone=active*np.exp(-((abs(x)-22)/6.8)**2-((y+61)/5.8)**2-((z-27)/7.4)**2)
    for _ in range(3):
        avg=np.stack([np.bincount(i,weights=h[j],minlength=len(v))/degree for h in after.T],axis=1)
        after+=.33*zone[:,None]*(avg-after)
    doc=json.loads((old/'app/Characters/candidate.ya14').read_text())
    assert [row[0] for row in doc['Offsets']]==list(range(len(v)))
    for row,d in zip(doc['Offsets'],after-v):
        row[1:]=(np.asarray(row[1:])+d).tolist()
    print('component range and affected vertices',delta.min(),delta.max(),np.count_nonzero(np.any(delta,axis=1)))
    np.savez(out/'fit.npz',before=fit['before'],after=after,source=v,faces=fit['faces'])
    (out/'Characters/candidate.ya14').write_text(json.dumps(doc))

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),float(sys.argv[3]))
