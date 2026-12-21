"""Compare the area and orientation of lid triangles to pre-closure poses."""
from pathlib import Path
import numpy as np,sys

def audit(root,app,all_frames=False):
    m=np.fromfile(root/'regions.bin','u1',offset=32)
    f=np.load(root/'fit.npz')['faces']
    f=f[(m[f]==1).all(1)]
    def samples(folder):
        s=np.fromfile(folder/'contacts.raw','<f4').reshape(26,2,len(m),3)[:,1]
        if all_frames:
            extra=np.fromfile(folder/'sweep.raw','<f4').reshape(24,11,len(m),3)
            s=np.concatenate((s,extra[[0,1,10,11],1:-1].reshape(-1,len(m),3)))
        return s
    a,b=samples(root),samples(app)
    assert np.array_equal(a[0],b[0])
    x,y,z=a[0,f].mean(1).T
    f=f[(abs(x)>17)&(abs(x)<81)&(abs(y)<32)&(z>-24)]
    def normals(v):
        p,q,r=v[f].astype(float).transpose(1,0,2)
        return np.cross(q-p,r-p)
    for j in [1,11,24,*range(26,len(a))]:
        n,h=normals(a[j]),normals(b[j])
        area=np.linalg.norm(h,axis=1)/np.linalg.norm(n,axis=1)
        orient=(h*n).sum(1)/(n*n).sum(1)
        print(j,*np.round([area.min(),area.max(),orient.min()],4),sum(orient<=0),sum(area<.4))
if __name__=='__main__':
    audit(Path(sys.argv[1]),Path(sys.argv[2]),'--all' in sys.argv)
