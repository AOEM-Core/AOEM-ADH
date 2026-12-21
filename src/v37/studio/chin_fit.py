"""Neutral chin contour study after registered front and profile review."""
from pathlib import Path
import json, sys
import numpy as np

def ramp(x):
    t=np.clip(x,0,1)
    return t*t*(3-2*t)

def shift(v,mask,faces):
    x,y,z=v.T
    # Preserve oral anatomy. Fade behind the jaw and toward the cheeks.
    support=ramp((-y-115)/41)*ramp((z+57)/34)*ramp((66-abs(x))/48)
    peak=np.exp(-((z+1)/12)**2)
    return np.where(mask==1,support*(5.1+3.3*peak)*ramp((26-z)/19),0)

def main(old,out,scale):
    fit=np.load(old/'fit.npz')
    v=fit['after']
    mask=np.fromfile(old/'app/regions.bin','u1',offset=32)
    delta=scale*shift(v,mask,fit["faces"])
    after=v.copy()
    after[:,1]+=delta
    # Fair the underside using the true quadrilateral one-ring. Pin the mouth and neck.
    q=fit["faces"].reshape(-1,6)[:,[0,1,2,5]]
    i,j=q.ravel(),np.roll(q,-1,axis=1).ravel()
    count=np.maximum(1,np.bincount(i,minlength=len(v)))
    x,y,z=v.T
    region=(mask==1)*ramp((-y-127)/27)*ramp((z+45)/19)*ramp((52-abs(x))/23)
    for _ in range(5):
        avg=np.stack([np.bincount(i,weights=h[j],minlength=len(v))/count for h in after.T],axis=1)
        after+=.39*region[:,None]*(avg-after)
    doc=json.loads((old/'app/Characters/candidate.ya14').read_text())
    assert [row[0] for row in doc['Offsets']]==list(range(len(v)))
    for row,d in zip(doc['Offsets'],after-v):
        row[1:]=(np.asarray(row[1:])+d).tolist()
    print('height range and count',delta.min(),delta.max(),np.count_nonzero(delta))
    np.savez(out/'fit.npz',before=fit['before'],after=after,source=v,faces=fit['faces'])
    (out/'Characters/candidate.ya14').write_text(json.dumps(doc))

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),float(sys.argv[3]))
