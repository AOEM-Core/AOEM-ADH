"""Factor the offline strip solver into local vertex weights and smooth blink responses."""
from support import strips
from pathlib import Path
import numpy as np,sys,hashlib,json
from scipy.interpolate import CubicSpline
src,corrected,dest=map(Path,sys.argv[1:])
n=(src/'regions.bin').stat().st_size-32
def read(p):return np.fromfile(p/'dense.raw','<f4').reshape(3,101,n,3)
v=read(src);d=read(corrected)-v
assert (dest/'YA14.bin').read_bytes()==(src/'YA14.bin').read_bytes()
t=np.linspace(0,1,101)
knots=t[::5]
B=CubicSpline(knots,np.eye(len(knots)),bc_type='natural')(t)
D=np.diff(B,n=2,axis=0)
index=[];curves=[]
new=v+d
for side,r,_ in strips(src):
    for sign in (1,-1):
        for k in range(3,9):
            ids=[];weights=[]
            for j in range(3,15):
                i=r[k,sign*j]
                if i<0:continue
                fall=min(1.,(j-2)/4.,(15-j)/3. if sign>0 else (14-j)/4.)
                w=fall*fall*(3-2*fall)
                if w>0:
                    ids.append(int(i));weights.append(w)
                    index.append([int(i),len(curves),w])
            coeff=np.einsum('mtij,i->mtj',d[:,:,ids,1:],weights)/np.dot(weights,weights)
            assert np.max(abs(d[:,:,ids,1:]-coeff[:,:,None]*np.array(weights)[None,None,:,None]))<1e-5
            if sign==1 and k in (4,5):
                # Roll the exterior forward where the fourth row falls behind its neighbours.
                a,b,c=[new[:,:,r[i,9],1:].astype(float) for i in (3,4,5)]
                ease=np.clip((t-.68)/.32,0,1)
                ease=ease*ease*(3-2*ease)
                span=np.maximum(.01,c[:,:,0]-a[:,:,0])
                fraction=np.clip((b[:,:,0]-a[:,:,0])/span,0,1)
                bow=a[:,:,1]+(c[:,:,1]-a[:,:,1])*fraction-b[:,:,1]
                lift=np.clip(bow+.28,0,1.02)*ease
                if k==4:coeff[:,:,1]+=lift
                else:coeff[:,:,0]-=np.minimum(lift,np.maximum(0,c[:,:,0]-b[:,:,0]-1.5))
            # Fix endpoints exactly, damp bending energy of the response, no playback history.
            A=np.vstack([B,35*D])
            samples=np.vstack([coeff.transpose(1,0,2).reshape(101,6),np.zeros((99,6))])
            fixed=samples[[0,100]]
            mid=np.linalg.lstsq(A[:,1:-1],samples-A[:,[0,-1]]@fixed,rcond=None)[0]
            pol=CubicSpline(knots,np.vstack([fixed[0],mid,fixed[1]]),bc_type='natural')
            curves.append(pol.c.transpose(1,0,2).reshape(20,4,3,2).tolist())
assert len(set(i for i,_,_ in index))==len(index)
record=dict(version=1,base=hashlib.sha256((dest/'YA14.bin').read_bytes()).hexdigest(),weights=index,segments=curves)
(dest/'lid_response.json').write_text(json.dumps(record,separators=(',',':'),allow_nan=False))
print(len(index),'vertices',len(curves),'strip responses')
