"""Run with app directory, fit.npz, local GLR directory, output CSV."""
import numpy as np,sys,csv,json
from pathlib import Path
root,fit,pred,dest=map(Path,sys.argv[1:])
v=np.load(fit)['after']
reg=json.loads((root/'registry.json').read_text())
raw=(root/'YA14.bin').read_bytes()
m=int(np.frombuffer(raw,'<i4',2)[1])
f=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)[:,[0,1,2,0,2,3]].reshape(-1,3)
views=json.loads((root/'views.json').read_text())['views']
with dest.open('w',newline='') as stream:
 w=csv.writer(stream)
 w.writerow('view id group packed editable u v sigma visible error dx dy'.split())
 for key,data in views.items():
    if not key.startswith('07_'):continue
    cx,cy,s,yaw=data['camera']
    c,d=np.cos(np.deg2rad(yaw)),np.sin(np.deg2rad(yaw))
    x,y,z=v.T
    pts=np.stack([cx+(c*x+d*z)*s/90,cy-y*s/90,c*z-d*x],1)
    tri=pts[f];a,b,h=tri.transpose(1,0,2);b=b-a;h=h-a
    det=b[:,0]*h[:,1]-b[:,1]*h[:,0]
    low=tri.min(1);high=tri.max(1)
    obs=np.load(next(pred.glob(key+'*.glr.npz')))
    errors=[]
    for j,r in enumerate(reg['points'][:729]):
        i=r['packed'];uv=obs['uv'][j];sigma=obs['sigma'].ravel()[j]
        row=[key,j,r['group'],i,int(r['editable']),*uv,sigma]
        if i<0:w.writerow(row+['missing','','','']);continue
        X,Y,Z=pts[i]
        t=np.where((low[:,0]<=X)&(high[:,0]>=X)&(low[:,1]<=Y)&(high[:,1]>=Y)&(high[:,2]>Z+.1)&(abs(det)>1e-10))[0]
        dx,dy=X-a[t,0],Y-a[t,1]
        u=(dx*h[t,1]-dy*h[t,0])/det[t];l=(dy*b[t,0]-dx*b[t,1])/det[t]
        seen=not np.any((u>=-1e-7)&(l>=-1e-7)&(u+l<=1.0000001)&(a[t,2]+u*b[t,2]+l*h[t,2]>Z+.1))
        delta=uv-pts[i,:2];err=np.linalg.norm(delta)
        w.writerow(row+[int(seen),err,*delta])
        if seen and r['editable'] and sigma<4:errors.append(err)
    print(key,len(errors),np.round(np.percentile(errors,[50,95,100]),2) if errors else '-')
