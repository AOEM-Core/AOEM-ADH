"""Compare surface sections in the two exported neutral meshes, in study units."""
from pathlib import Path
import sys
import numpy as np

def section(app,profiles=None):
    lines=(app/'candidate.obj').read_text().splitlines()
    v=np.array([list(map(float,s.split()[1:])) for s in lines if s.startswith('v ')])
    f=np.array([list(map(int,s.split()[1:])) for s in lines if s.startswith('f ')])-1
    mask=np.fromfile(app/'regions.bin','u1',offset=32)
    f=f[:,[0,1,2,0,2,3]].reshape(-1,3)
    a,b,c=v[f[(mask[f]==1).all(1)]].transpose(1,0,2)
    e=b-a
    g=c-a
    den=e[:,0]*g[:,1]-e[:,1]*g[:,0]
    den[abs(den)<1e-10]=np.nan
    def depth(x,y):
        i,j=x-a[:,0],y-a[:,1]
        u=(i*g[:,1]-j*g[:,0])/den
        w=(e[:,0]*j-e[:,1]*i)/den
        return (a[:,2]+u*e[:,2]+w*g[:,2])[(u>=0)&(w>=0)&(u+w<=1)].max()
    for side in [-1,1]:
        sections=np.array([[depth(side*x,y) for y in range(15,51)] for x in range(39,52)])
        if profiles is not None:
            profiles.append(np.median(sections,axis=0).round(4).tolist())
        print(side,'ridge minus upper lid, median',round(float(np.median(sections[:,17:].max(1)-sections[:,0])),3))
    return v,mask

if __name__=='__main__':
    v,m=section(Path(sys.argv[1]))
    w,n=section(Path(sys.argv[2]))
    assert np.array_equal(m,n)
    print('XY peak',abs(v[:,:2]-w[:,:2]).max(),'eye meshes peak',abs(v[m&6>0]-w[m&6>0]).max())
