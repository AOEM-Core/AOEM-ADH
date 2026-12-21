"""Independent orthographic eye exposure audit. Coordinates in study units."""
from pathlib import Path
import numpy as np,sys

def depth(v,f,side,rate,start=22,span=58):
    pts=v[f].astype(float)
    pts[:,:,0]=(side*pts[:,:,0]-start)*rate
    pts[:,:,1]=(pts[:,:,1]+20)*rate
    w,h=span*rate,42*rate
    lo=np.maximum(np.ceil(pts[:,:,:2].min(1)),0).astype(int)
    hi=np.minimum(np.floor(pts[:,:,:2].max(1)),[w-1,h-1]).astype(int)
    dx,dy=np.maximum(0,hi+1-lo).T
    n=dx*dy
    idx=np.repeat(np.arange(len(n)),n)
    j=np.arange(len(idx))-np.repeat(n.cumsum()-n,n)
    x=lo[idx,0]+j%dx[idx]
    y=lo[idx,1]+j//dx[idx]
    a,b,c=pts.transpose(1,0,2)
    e,g=b-a,c-a
    det=e[:,0]*g[:,1]-e[:,1]*g[:,0]
    det[abs(det)<1e-10]=np.nan
    X,Y=x-a[idx,0],y-a[idx,1]
    u=(X*g[idx,1]-Y*g[idx,0])/det[idx]
    t=(Y*e[idx,0]-X*e[idx,1])/det[idx]
    z=a[idx,2]+u*e[idx,2]+t*g[idx,2]
    keep=(u>=0)&(t>=0)&(u+t<=1)
    result=np.full((h,w),-np.inf)
    np.maximum.at(result,(y[keep],x[keep]),z[keep])
    return result

def audit(app,rate=8):
    m=np.fromfile(app/'regions.bin','u1',offset=32)
    f=np.load(app/'fit.npz')['faces']
    skin,eye=[f[((m[f]&bit)>0).all(1)] for bit in (1,6)]
    seq=np.fromfile(app/'contacts.raw','<f4').reshape(26,2,len(m),3)[:,1]
    for j in [0,1,11,24]:
        for side in (-1,1):
            v=seq[j]
            visible=depth(v,eye,side,rate)>depth(v,skin,side,rate)
            widths=visible.sum(0)/rate
            print(j,side,'area max central',round(widths.sum()/rate,3),widths.max(),widths[23*rate])
def oblique(app,rate=6):
    m=np.fromfile(app/'regions.bin','u1',offset=32)
    f=np.load(app/'fit.npz')['faces']
    skin,eye=[f[((m[f]&bit)>0).all(1)] for bit in (1,6)]
    seq=np.fromfile(app/'contacts.raw','<f4').reshape(26,2,len(m),3)[:,1]
    for yaw,pitch in [(-60,0),(-32,0),(0,0),(32,0),(60,0),(0,-20),(0,20)]:
        u,t=np.deg2rad([yaw,pitch])
        c,s=np.cos(u),np.sin(u)
        a,b=np.cos(t),np.sin(t)
        R=np.array([[c,0,s],[0,1,0],[-s,0,c]])
        R=np.array([[1,0,0],[0,a,-b],[0,b,a]])@R
        areas=[]
        for j in (1,11,24):
            v=seq[j]@R.T
            visible=depth(v,eye,1,rate,-100,200)>depth(v,skin,1,rate,-100,200)
            areas.append(np.count_nonzero(visible)/rate**2)
        print(yaw,pitch,np.round(areas,3))

if __name__=='__main__':
    for name in sys.argv[1:]:
        if name=='--angles':continue
        print(Path(name))
        (oblique if '--angles' in sys.argv else audit)(Path(name))
