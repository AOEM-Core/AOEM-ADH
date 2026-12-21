"""Angular mismatch in a common canthus frame. Crop-specific fit diagnostic."""
from pathlib import Path
from scipy.interpolate import RegularGridInterpolator
from directions import sample
import sys,numpy as np,csv
orig,trial,photo,output=map(Path,sys.argv[1:])
A=np.load(orig);B=np.load(trial)
table=sample(photo)
def score(mesh):
    data=[[],[]]
    for m in B['charts']:
        P=mesh['world_mm'][m][...,:2].copy()
        P[:,:,0]*=np.sign(P[0,36,0])
        lim=P[0,[11,64],0]
        P=(P-[lim[0],P[0,36,1]])/(lim[1]-lim[0])
        for axis in (1,0):
            q=P[::4] if axis else P[:,::4]
            v=np.diff(q,axis=axis).reshape(-1,2)
            a=np.arctan2(v[:,axis],v[:,1-axis])
            c=(.5*(np.take(q,np.arange(q.shape[axis]-1),axis=axis)+np.take(q,np.arange(1,q.shape[axis]),axis=axis))).reshape(-1,2)
            x,y=c.T
            field=RegularGridInterpolator(([.16,.30,.46,.60],[.15,.32,.50,.68,.85]),table[1-axis])
            take=(x>=.12)&(x<=.88)&(y>=.105)&(y<=.65)
            tgt=np.arctan(field(np.c_[y.clip(.16,.60),x.clip(.15,.85)]))
            angle=np.degrees(abs((a-tgt+np.pi/2)%np.pi-np.pi/2))
            data[1-axis].extend(zip(x[take],y[take],angle[take]))
    return data
with output.open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['mesh','direction','region','n','mean_deg','p95_deg'])
    for name,mesh in [('V13',A),('trial',B)]:
        for label,vals in zip(('row','column'),score(mesh)):
            x,y,ang=np.array(vals).T
            for region,take in [('total',x>0),('inner',x<.36),('middle',(x>=.36)&(x<=.64)),('outer',x>.64)]:
                row=[name,label,region,take.sum(),round(float(ang[take].mean()),3),round(float(np.percentile(ang[take],95)),3)]
                print(*row)
                w.writerow(row)
