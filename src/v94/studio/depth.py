"""Front rays on a fixed grid between lower lid and cheek, registered static heads."""
from pathlib import Path
import numpy as np
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v74/studio'))
from readback import bvh

def depth(d,rays):
    q=d['q']
    faces=np.vstack([q[:,[0,1,2]],q[:,[0,2,3]],d['extra']])
    tree=bvh(d['world_mm'],faces)
    def trace(x,y):
        pt,normal,i,_=tree.ray_cast((x,y,140),(0,0,-1),120)
        if pt is None or i>=2*len(q): raise ValueError('Not skin')
        return pt.z
    return np.array([trace(x,y) for x,y in rays.reshape(-1,2)]).reshape(rays.shape[:2])
def run(data):
    ref,base,*trials=data
    for t in data:
        for key in ('q','frame','counts','extra'):
            if not np.array_equal(base[key],t[key]): raise ValueError('Different frame/mesh')
    p=base['world_mm']
    for g in base['lower']:
        k=np.sign(p[g[0,36],0])
        row=p[g[0,14:60]]
        x=np.linspace(20,37,69)
        y=np.interp(x,k*row[:,0],row[:,1])
        a,b=np.meshgrid(x*k,np.arange(.5,10.01,.25))
        rays=np.stack([a,y-b],2)
        target=depth(ref,rays)
        if not trials:
            with (Path(sys.argv[sys.argv.index("--")+1])/("field%d.npz"%k)).open("xb") as f:
                np.savez(f,x=x,y=y,b=b[:,0],delta=target-depth(base,rays))
        for t in [base]+trials:
            diff=depth(t,rays)-target
            print(k,'signed/absolute per strip',[(round(float(d.mean()),4),round(float(abs(d).mean()),4)) for d in np.split(diff,[10,23])])
if __name__=='__main__':
    run([dict(np.load(f)) for f in sys.argv[sys.argv.index('--')+2:]])



