from sections import *
from aperture import depth
def oblique(app,rate=6):
    m=np.fromfile(app/'regions.bin','u1',offset=32)
    f=np.load(app/'fit.npz')['faces']
    skin=f[globals()["skin"]|socket];eye=f[globe]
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


oblique(root,8)
