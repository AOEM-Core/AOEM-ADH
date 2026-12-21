"""Neutral-only orbital depth study. Units are 1/90 of nominal pupil separation."""
from pathlib import Path
import json, sys
import numpy as np

def ramp(x):
    t=np.clip(x,0,1)
    return t*t*(3-2*t)

def shift(v,mask):
    x,y,z=v.T
    u=abs(x)
    # Stay clear of the median profile and temples.
    window=ramp((u-5)/31)*ramp((102-u)/44)*ramp((z+36)/26)
    h=y+0.23*(u-45)
    ridge=np.exp(-((h-38)/28)**2)*ramp((h-9)/23)
    fill=np.exp(-((h-19)/13)**2)*ramp((h-6)/13)*ramp((y-9)/10)
    d=window*(2.7*fill-5.4*ridge)*ramp((100-h)/20)
    return np.where(mask==1,d,0)

def main(old,out,scale):
    fit=np.load(old/'fit.npz')
    v=fit['after']
    mask=np.fromfile(old/'app/regions.bin','u1',offset=32)
    delta=scale*shift(v,mask)
    after=v.copy()
    after[:,2]+=delta
    doc=json.loads((old/'app/Characters/candidate.ya14').read_text())
    assert [row[0] for row in doc['Offsets']]==list(range(len(v)))
    for row,d in zip(doc['Offsets'],delta):
        row[3]+=float(d)
    print('depth range and count',delta.min(),delta.max(),np.count_nonzero(delta))
    np.savez(out/'fit.npz',before=fit['before'],after=after,source=v,faces=fit['faces'])
    (out/'Characters/candidate.ya14').write_text(json.dumps(doc))

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),float(sys.argv[3]))
