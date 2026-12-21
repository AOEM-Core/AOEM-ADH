"""Smooth angular tilt across the forward part of a closed lid pair."""
import numpy as np
from pathlib import Path
import sys

def ramp(t):
    u=np.clip(t,0,1)
    return u*u*(3-2*u)
def apply(d,gain):
    p=d['world_mm']
    n=int(d['counts'][0])
    out=p.copy()
    for g in d['charts']:
        s=np.sign(p[g[0,36],0])
        eye=p[n:][p[n:,0]*s>0]
        rear=eye[eye[:,2]<np.median(eye[:,2])]
        c=np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],(rear*rear).sum(1),rcond=None)[0][:3]
        x,y,z=(p[:n]-c).T
        angle=np.arctan2(s*x,z)
        r=np.sqrt(x*x+y*y+z*z)
        h=p[:n,1]-p[g[0,35],1]

        w=ramp((24-r)/8)*ramp((10-abs(h))/6)*ramp((s*p[:n,0]-16)/5)*ramp((1.6-angle)/.48)*ramp((angle+.7)/.4)

        from scipy.interpolate import PchipInterpolator
        row=g[0]
        hh=p[row,1]
        low=41
        anchors=np.array([22,27,32,37,low,46,50,54,58])
        heights=hh[anchors].copy()
        heights[1:5]=hh[35]+np.array([.29,.084,.052,-.023])*gain
        heights[5:7]-=np.array([.12,.047])*gain
        aa=angle[row[anchors]]
        ht=PchipInterpolator(aa,heights)
        ix=np.arange(22,59)
        aa=angle[row[ix]]
        corr=PchipInterpolator(aa,ht(aa)-hh[ix])
        correction=corr(aa)
        correction[1:10]=np.interp(ix[1:10],[22,25,29,32],[0,.18,.095,correction[10]])
        corr=PchipInterpolator(aa,correction)
        change=w*corr(np.clip(angle,aa[0],aa[-1]))
        ids=np.flatnonzero(abs(change)>1e-8)
        ca,sa=np.cos(np.radians(0)),np.sin(np.radians(0))
        horizontal=s*x[ids]*ca-z[ids]*sa
        depth=s*x[ids]*sa+z[ids]*ca
        rr=np.hypot(y[ids],depth)
        lat=np.arctan2(y[ids],depth)+change[ids]/np.maximum(rr,.1)
        a=rr*np.cos(lat)
        out[ids]=np.stack([s*(horizontal*ca+a*sa),rr*np.sin(lat),a*ca-horizontal*sa],1)+c
    u,l=d['contact']
    if not np.array_equal(out[u],out[l]): raise ValueError('contact')
    d['fit']+=(out-p)/d['mm']
    d['world_mm']=out
if __name__=='__main__':
    with np.load(sys.argv[1]) as src:
        d=dict(src)
    apply(d,float(sys.argv[3]),)
    with Path(sys.argv[2]).open('xb') as f:
        np.savez(f,**d)







