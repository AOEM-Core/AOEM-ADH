"""Fit symmetric supraorbital depth from registered eye-relative profile residuals."""
import sys,csv,json
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

def ramp(t):
    t=np.clip(t,0,1)
    return t*t*(3-2*t)

def basis(v,mask):
    x,y,z=v.T
    u=abs(x)
    # Separate the medial brow transition from the lateral ridge.
    # The lateral observations disagree across views. Keep that zone fixed.
    w=(mask==1)*ramp((y-5)/10)*ramp((u-4)/11)*ramp((44-u)/20)*ramp((z-3)/12)
    w*=np.exp(-((u-18)/16)**2)*ramp((39-y)/16)
    return w[:,None]*np.exp(-((y[:,None]-[13,27,40])/14)**2)

def samples(app,coverage,v):
    rows=list(csv.DictReader(coverage.open()))
    views=json.loads((app/'views.json').read_text())['views']
    for key in ['07_04','07_06','07_01','07_03']:
        x,y,s,yaw=views[key]['camera']
        c,d=np.cos(np.radians(yaw)),np.sin(np.radians(yaw))
        hit=[r for r in rows if r['view']==key and r['group'] in ('brows','eyes') and r['visible']=='1' and r['editable']=='1' and float(r['sigma'])<4 and v[int(r['packed']),0]*d<0]
        ids=np.array([int(r['packed']) for r in hit])
        eye=np.array([r['group']=='eyes' for r in hit])
        uv=np.array([[float(r['u']),float(r['v'])] for r in hit])
        a=v[ids]@np.array([[c,0,d],[0,-1,0]]).T*s/90+[x,y]
        if eye.sum()<10 or (~eye).sum()<3:raise ValueError(key)
        a+=np.median((uv-a)[eye],axis=0)
        yield key,ids[~eye],d*s/90,a[~eye],uv[~eye]

def main(old,coverage,out,strength):
    if not 0<=strength<=1 or out.resolve()==(old/'app').resolve():raise ValueError('use separate destination and 0..1 weight')
    fit=np.load(old/'fit.npz')
    v=fit['after']
    mask=np.fromfile(old/'app/regions.bin','u1',offset=32)
    B=basis(v,mask)
    obs=list(samples(old/'app',coverage,v))
    def fun(p):
        return np.concatenate([a[:,0]-uv[:,0]+d*(B[idx]@p) for key,idx,d,a,uv in obs]+[p,1.5*np.diff(p)])
    p=least_squares(fun,np.zeros(3),loss='soft_l1',f_scale=2).x
    dz=B@p*strength
    faces=fit['faces']
    a,b=faces.ravel(),np.roll(faces,1,axis=1).ravel()
    edge=np.linalg.norm(v[a]-v[b],axis=1)
    slope=np.max(np.abs(dz[a]-dz[b])/np.maximum(edge,1e-8))
    gain=min(1,.16/max(slope,1e-8))
    dz*=gain
    print('edge gradient and attenuation',slope,gain)
    print('coefs',p,'range',dz.min(),dz.max(),'count',np.count_nonzero(dz))
    for key,i,d,a,u in obs:
        err=a[:,0]-u[:,0]
        print(key,len(i),'mean abs before/after, max before/after',np.round([abs(err).mean(),abs(err+d*dz[i]).mean(),abs(err).max(),abs(err+d*dz[i]).max()],3))
    if strength==0:return
    doc=json.loads((old/'app/Characters/candidate.ya14').read_text())
    assert [row[0] for row in doc['Offsets']]==list(range(len(v)))
    for row,z in zip(doc['Offsets'],dz):row[3]+=float(z)
    after=v.copy()
    after[:,2]+=dz
    np.savez(out/'fit.npz',before=fit['before'],after=after,source=v,faces=fit['faces'])
    (out/'Characters/candidate.ya14').write_text(json.dumps(doc))

if __name__=='__main__':
    main(*map(Path,sys.argv[1:4]),float(sys.argv[4]))
