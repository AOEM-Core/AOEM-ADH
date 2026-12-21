"""Compare two closed heads at native model scale. Read-only sections, no rig edits."""
import csv
import sys
from pathlib import Path
import numpy as np

root, app, out = map(Path,sys.argv[1:])
old = np.load(root/'v68/patch.npz')
test = np.load(root/'v69/patch.npz')
ref = np.load(out/'wrap13.npz')
op = np.load(out/'wrap13-open.npz')
mm = float(ref['mm'])
raw = (app/'YA14.bin').read_bytes()
n,m,_,k = np.frombuffer(raw,'<i4',4)
ix = np.frombuffer(raw,'<i4',n,16+16*m+4*k)
assert np.array_equal(np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4),old['baseq'])
assert np.array_equal(test['base'],old['fit'])
def carry(group,ids):
    return np.r_[group,np.zeros(max(0,ids.max()+1-len(group)),group.dtype)][ids]
group = carry(carry(ix, old['ids']),test['ids'])
assert np.array_equal(np.bincount(group)[1:],np.bincount(ix)[1:])
assert np.array_equal(test['fit'][group>0], old['base'][ix>0])
assert np.array_equal(op['world_mm'][ref['counts'][0]:],ref['world_mm'][ref['counts'][0]:])
assert np.array_equal(op['q'],ref['q']) and np.array_equal(op['cage'],ref['cage'])

def front(p,faces,x,h,back=False):
    a = p[faces]
    b = np.roll(a,1,axis=1)
    mask=(a[:,:,0]>x)!=(b[:,:,0]>x)
    a,b=a[mask],b[mask]
    c = a+(b-a)*((x-a[:,0])/(b[:,0]-a[:,0]))[:,None]
    u,v=c.reshape(-1,2,3).transpose(1,0,2)
    d=[]
    for y in h:
        take=(u[:,1]>y)!=(v[:,1]>y)
        i,j=u[take],v[take]
        z=i[:,2]+(y-i[:,1])*(j[:,2]-i[:,2])/(j[:,1]-i[:,1])
        d.append((z.min() if back else z.max()) if len(z) else np.nan)
    return np.array(d)

def center(p):
    posterior=p[p[:,2]<np.median(p[:,2])]
    a=np.c_[2*posterior,np.ones(len(posterior))]
    ans=np.linalg.lstsq(a,(posterior**2).sum(1),rcond=None)[0]
    c=ans[:3]
    r=np.linalg.norm(posterior-c,axis=1)
    return c,r.mean(),r.std()

def cuts(name,side):
    if name=='V13':
        p=ref['world_mm'].copy()
        q=ref['q']
        tf=ref['extra']
    else:
        p=test['fit']*mm
        q=test['q']
        eye=q[(group[q]>0).all(1)]
        tf=eye[:,[0,1,2,0,2,3]].reshape(-1,3)
        q=q[(group[q]==0).all(1)]
    p-=p[p[:,2].argmax()].copy()
    eyes=tf[(p[tf,0]*side>0).all(1)]
    ball=p[np.unique(eyes)]
    c,r,std=center(ball)
    h=np.arange(-16,20.01,.05)
    y=h+c[1]
    skin=front(p,q[:,[0,1,2,0,2,3]].reshape(-1,3),c[0],y)
    z=front(p,eyes,c[0],y)
    rear=front(p,eyes,c[0],y,True)
    bridge=front(p,q[:,[0,1,2,0,2,3]].reshape(-1,3),0.,y)
    # Sag at globe level relative to the chord spanning +/- 5 model mm.
    mid=np.argmin(abs(h))
    rise=skin[mid]-(skin[mid-100]+skin[mid+100])/2
    depth=skin[mid]-z[mid]
    line=[name,side,*c,r,std,ball[:,2].max(),z[mid],skin[mid],depth,rise,bridge[mid],skin[mid]-bridge[mid]]
    print(name,side,np.round(line[2:],3))
    return line, np.c_[h,skin,z,rear,bridge]

with (out/'depth.csv').open('w',newline='') as file:
    w=csv.writer(file)
    w.writerow('branch x_sign cx cy cz radius rear_fit_sd eye_front eye_axial skin_axial skin_minus_eye chord_rise midline_z skin_lead'.split())
    for name in ('V13','V14.69'):
        for sign in (-1,1):
            line,cut=cuts(name,sign)
            w.writerow(line)
            np.savetxt(out/f'{name}_{sign}.csv',cut,delimiter=',',header='y_wrt_eye,skin_z_wrt_nose,eye_z_wrt_nose,rear_z_wrt_nose,midline_z_wrt_nose',comments='')
