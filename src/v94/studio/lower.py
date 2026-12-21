"""Lower lid row redistribution and feathered depth transfer on a fixed frontal grid."""
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator,RegularGridInterpolator
from scipy.ndimage import gaussian_filter,gaussian_filter1d
import sys
def ramp(t):
    a=np.clip(t,0,1)
    return a*a*(3-2*a)
def fit(d,source,gain):
    p=d['world_mm']
    out=p.copy()
    for g in d['lower']:
        k=np.sign(p[g[0,36],0])
        f=np.load(source/('field%d.npz'%k))
        v=p[g[:30,12:65]].copy()
        h=v[:,:,1]
        row,col=np.indices(h.shape)
        w=ramp(col/10)*ramp((52-col)/10)*ramp(row/4)*ramp((29-row)/12)
        ideal=gaussian_filter1d(h,4,axis=1)
        for j in range(1,52):
            xyz=v[:,j].copy()
            y=-xyz[:,1]
            if np.any(np.diff(y)<=0):
                continue
            t=y+w[:,j]*(h[:,j]-ideal[:,j])*.85
            if np.any(np.diff(t)<.45*np.diff(y)): raise ValueError('Compressed')
            v[1:-1,j]=PchipInterpolator(y,xyz)(t[1:-1])
        x=k*v[:,:,0]
        below=np.interp(x,f['x'],f['y'])-v[:,:,1]
        field=RegularGridInterpolator((f['b'],f['x']),gaussian_filter(f['delta'],(2.5,5)),bounds_error=False,fill_value=0)
        fade=ramp((x-20)/3)*ramp((37-x)/3)*ramp((below-.5)/1.5)*ramp((10-below)/3)
        dz=field((below,x))*fade*gain*w
        extended=np.vstack([-dz[:0:-1],dz,-dz[-2::-1]])
        dz=gaussian_filter1d(extended,3.8,axis=0)[29:59]
        dz[[0,-1]]=0
        v[:,:,2]+=dz
        print(k,dz.min(),dz.max())
        out[g[:30,12:65]]=v
    lock=np.r_[d['charts'].ravel(),d['contact'].ravel(),d['lower'][:,0].ravel(),d['extra'].ravel()]
    if not np.array_equal(out[lock],p[lock]): raise ValueError('protected geometry moved')
    d['fit']+=(out-p)/d['mm']
    d['world_mm']=out
if __name__=='__main__':
    with np.load(sys.argv[1]) as src:
        d=dict(src)
    fit(d,Path(sys.argv[2]),float(sys.argv[4]))
    with Path(sys.argv[3]).open('xb') as f:
        np.savez(f,**d)

