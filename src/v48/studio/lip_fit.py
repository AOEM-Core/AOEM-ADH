"""Fit the mouth corners with a shared displacement field for both lip banks."""
from pathlib import Path
import sys,json
import numpy as np
from lip_section import sections,read,target

def ramp(t):
    t=np.clip(t,0,1)
    return t*t*(3-2*t)

def solve(app,v,mask,faces):
    goal,_=target(app)
    banks=read(app)[1]
    samples=list(sections(v,banks))
    # A locally affine vertical shear leaves opposing edges at the same x
    # in contact. Fit its slope on both sides together.
    x,y,z=v.T
    u=np.abs(x)
    window=ramp((54-u)/18)*ramp((y+139)/22)*ramp((-y-67)/19)*ramp((z+9)/17)
    basis=np.clip(u-10,0,15)*window*((mask&1)!=0)
    a=[];b=[]
    for station,_,height,clearance,ids,weights in samples:
        if 14<=abs(station)<=26:
            a.append(weights@basis[ids])
            b.append(goal(station)-height)
    slope=.55*np.clip(np.dot(a,b)/np.dot(a,a),-.15,.15)
    result=np.zeros_like(v)
    result[:,1]=basis*slope
    return result,slope

def main(old,out,scale):
    if not 0<=scale<=1 or (old/'app').resolve()==out.resolve():
        raise ValueError("Use an independent output folder and a weight in [0,1]")
    fit=np.load(old/'fit.npz')
    v=fit['after']
    mask=np.fromfile(old/'app/regions.bin','u1',offset=32)
    delta,slope=solve(old/'app',v,mask,fit["faces"])
    delta*=scale
    after=v+delta
    if not np.isfinite(after).all():raise ValueError('non-finite solution')
    doc=json.loads((old/'app/Characters/candidate.ya14').read_text())
    assert [row[0] for row in doc['Offsets']]==list(range(len(v)))
    if doc.get('CornerSlope',0):raise ValueError('Use the unwarped base for refitting')
    doc['CornerSlope']=float(scale*slope)
    print('corner slope',doc['CornerSlope'])
    print('component range and affected vertices',delta.min(),delta.max(),np.count_nonzero(np.any(delta,axis=1)))
    np.savez(out/'fit.npz',before=fit['before'],after=after,source=v,faces=fit['faces'])
    (out/'Characters/candidate.ya14').write_text(json.dumps(doc))

if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]),float(sys.argv[3]))
