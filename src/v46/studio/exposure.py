from pathlib import Path
import sys
import numpy as np
from aperture import depth

def audit(app,rate=10):
    m=np.fromfile(app/'regions.bin','u1',offset=32)
    f=np.load(app/'fit.npz')['faces']
    skin,eye=[f[((m[f]&bit)>0).all(1)] for bit in (1,6)]
    poses=np.fromfile(app/'contacts.raw','<f4').reshape(26,2,len(m),3)[:,1]
    for j in (1,11,24):
        for yaw,pitch in [(-32,0),(0,0),(32,0),(0,-20)]:
            u,t=np.deg2rad([yaw,pitch])
            c,s=np.cos(u),np.sin(u)
            a,b=np.cos(t),np.sin(t)
            R=np.array([[c,0,s],[0,1,0],[-s,0,c]])
            R=np.array([[1,0,0],[0,a,-b],[0,b,a]])@R
            v=poses[j]@R.T
            z=depth(v,eye,1,rate,-100,200)
            y,x=np.where(z>depth(v,skin,1,rate,-100,200))
            xyz=np.c_[x/rate-100,y/rate-20,z[y,x]]@R
            count,edges=np.histogram(abs(xyz[:,0]),bins=[0,32,38,48,58,68,100])
            print(j,yaw,pitch,round(len(x)/rate**2,3),count)
if __name__=='__main__':audit(Path(sys.argv[1]))
