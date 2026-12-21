"""Neutral-only orbital depth study. Units are 1/90 of nominal pupil separation."""
from pathlib import Path
import json, sys
import numpy as np

def ramp(x):
    t=np.clip(x,0,1)
    return t*t*(3-2*t)

def surface(v,faces,mask):
    # Front depth of the skin only. Do not average through the eyelid into the globe.
    out=np.full((160,220),-np.inf)
    for a,b,c in v[faces[(mask[faces]==1).all(1)]]:
        if max(a[2],b[2],c[2]) < -45: continue
        i,j=np.maximum(np.ceil(np.minimum(np.minimum(a,b),c)[:2]).astype(int),[-110,-30])
        k,l=np.minimum(np.floor(np.maximum(np.maximum(a,b),c)[:2]).astype(int),[109,129])
        if i>k or j>l: continue
        e,g=b-a,c-a
        d=e[0]*g[1]-e[1]*g[0]
        if abs(d)<1e-8: continue
        x,y=np.arange(i,k+1)-a[0],np.arange(j,l+1)[:,None]-a[1]
        u=(x*g[1]-y*g[0])/d
        w=(e[0]*y-e[1]*x)/d
        patch=out[j+30:l+31,i+110:k+111]
        np.maximum(patch,np.where((u>=0)&(w>=0)&(u+w<=1),a[2]+e[2]*u+g[2]*w,-np.inf),out=patch)
    return out

def shift(v,mask,faces):
    from scipy.ndimage import gaussian_filter, map_coordinates
    x,y,z=v.T
    u=abs(x)
    # Recess the supraorbital soft tissue with a wide forehead transition.
    window=ramp(u/42)*ramp((105-u)/42)*ramp((z+40)/24)
    h=y+0.19*(u-43)
    ridge=ramp((h-13)/16)*np.exp(-((h-34)/36)**2)*ramp((114-h)/28)
    bridge=ramp((u-2)/16)*ramp((34-u)/14)*ramp((z-6)/11)
    root=np.exp(-((y-11)/18)**2)*ramp((y+20)/18)*ramp((52-y)/24)
    d=-1.1*ridge*window-1.2*root*bridge
    fold=ramp((y-9)/7)*np.exp(-((h-15)/9)**2)
    d+=1.7*fold*window
    moved=v.copy()
    moved[:,2]+=d
    depth=surface(moved,faces,mask)
    valid=np.isfinite(depth)
    low=gaussian_filter(np.where(valid,depth,0.),6)/np.maximum(gaussian_filter(valid.astype(float),6),1e-6)
    sample=lambda arr:map_coordinates(arr,[y+30,x+110],order=1,mode='nearest')
    blend=ramp((y-13)/8)*ramp((75-y)/28)*ramp((84-u)/20)*ramp(u/17)
    outer=ramp(1-abs(sample(np.where(valid,depth,-100))-moved[:,2])/3)
    d+=blend*outer*np.clip(sample(low)-moved[:,2],-2.5,2.5)
    return np.where(mask==1,d,0)

def main(old,out,scale):
    fit=np.load(old/'fit.npz')
    v=fit['after']
    mask=np.fromfile(old/'app/regions.bin','u1',offset=32)
    delta=scale*shift(v,mask,fit["faces"])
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
