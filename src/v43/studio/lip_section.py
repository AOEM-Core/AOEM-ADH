"""Depth-matched section analysis of the lip surfaces, in model units."""
from pathlib import Path
import numpy as np
import json,sys
from seam import curve

def read(app):
    fit=np.load(app/'fit.npz')
    m=np.fromfile(app/'regions.bin','u1',offset=32)
    f=fit['faces']
    return fit['after'],[f[((m[f]&b)!=0).all(1)] for b in (8,16)]

def sample(v,f,x,sign,depths):
    tri=v[f]
    ok=(tri[:,:,0].min(1)<=x)&(tri[:,:,0].max(1)>=x)
    idx=f[ok]
    p,q,r=v[idx].transpose(1,0,2)
    u=q-p
    w=r-p
    det=u[:,0]*w[:,2]-u[:,2]*w[:,0]
    det[abs(det)<1e-10]=np.nan
    dx=x-p[:,0]
    dz=depths[:,None]-p[:,2]
    a=(dx*w[:,2]-dz*w[:,0])/det
    b=(dz*u[:,0]-dx*u[:,2])/det
    weight=np.stack([1-a-b,a,b],2)
    y=p[:,1]+a*u[:,1]+b*w[:,1]
    y[~(weight>=-1e-8).all(2)]=sign*np.inf
    k=np.argmin(sign*y,axis=1)
    i=np.arange(len(k))
    return y[i,k],idx[k],weight[i,k]

def sections(v,faces):
    # At each lateral station find the closest vertical approach along
    # identical depth rays. Retain the triangle and barycentric coordinates.
    z=np.arange(10.,42.,.025)
    for x in np.arange(-26,26.1,.5):
        top,bot=[sample(v,f,x,s,z) for f,s in zip(faces,[1,-1])]
        gap=top[0]-bot[0]
        k=gap.argmin()
        if not np.isfinite(gap[k]):continue
        yield x,z[k],(top[0][k]+bot[0][k])/2,gap[k],np.r_[top[1][k],bot[1][k]],np.r_[top[2][k],bot[2][k]]*.5

def target(app):
    meta=next(row for row in json.loads((app/'references.json').read_text(encoding='utf8')) if row['key']=='03_04')
    path=curve(meta['guides'][3]['reference'])
    s=meta['span']/90
    assert np.all(np.diff(path[:,0])>=0)
    return lambda x:(meta['cy']-np.interp(meta['cx']+x*s,*path.T))/s,s

if __name__=='__main__':
    for name in sys.argv[1:]:
        app=Path(name)
        goal,s=target(app)
        data=np.array([row[:4] for row in sections(*read(app))])
        x,z,y,gap=data.T
        print(app.name,'sections',len(x),'min/max vertical clearance',np.round([min(gap),max(gap)],4))
        for region in (abs(x)<=14,abs(x)>14,np.ones_like(x,bool)):
            e=(goal(x)-y)[region]*s
            print('count signed MAE P95 max',len(e),np.round([np.mean(e),abs(e).mean(),np.percentile(abs(e),95),abs(e).max()],3))
        print('station, depth, height, gap, desired lift')
        print(np.column_stack((data,goal(x)-y))[::8].round(3))
