"""Independent evaluation of globe registration and rigidity in exported poses."""
from pathlib import Path
import sys,json,numpy as np

def audit(root):
    raw=(root/'YA14.bin').read_bytes()
    n,m,k,l=np.frombuffer(raw,'<i4',4)
    offset=16+16*m+4*l
    eye=np.frombuffer(raw,'<i4',n,offset)
    joints=np.frombuffer(raw,'<f4',12,offset+4*n).reshape(4,3)
    poses=np.fromfile(root/'contacts.raw','<f4').reshape(26,2,n,3)[:,1].astype(float)
    for side in [1,2]:
        group=eye==side
        u=poses[0,group]
        t=u[u[:,2]<=u[:,2].mean()+3]
        x=np.linalg.lstsq(np.c_[2*t,np.ones(len(t))],np.sum(t*t,axis=1),rcond=None)[0]
        center=x[:3]
        print('eye',side,'fit',center.round(4),'prior',joints[1+side].round(4),'distance',round(np.linalg.norm(center-joints[1+side]),5))
        rhs=[];lhs=[];deviation=[]
        for j in [6,8,9,10,24]:
            v=poses[j,group]
            a=u-u.mean(0);b=v-v.mean(0)
            U,S,W=np.linalg.svd(a.T@b)
            R=U@W
            assert np.linalg.det(R)>.99
            lhs.extend((np.eye(3)-R).T);rhs.extend(v.mean(0)-u.mean(0)@R)
            deviation.append(np.linalg.norm(a@R-b,axis=1).max())
        pivot=np.linalg.lstsq(lhs,rhs,rcond=None)[0]
        print('motion pivot',pivot.round(5),'residual to fit',round(np.linalg.norm(center-pivot),6),'shape max',np.round(deviation,6))
if __name__=='__main__':
    for p in sys.argv[1:]:
        print(p);audit(Path(p))
