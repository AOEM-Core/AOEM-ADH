"""Check true nasal lining and exterior triangles, including deformed states."""
from pathlib import Path
import numpy as np,sys,json
def measure(app):
    fit=np.load(app/'fit.npz')
    v=fit['after']
    x,y,z=fit['source'].T
    mask=np.fromfile(app/'regions.bin','u1',offset=32)
    zone=(abs(x)<36)&(y<-38)&(y>-78)&(z>11)&(mask<=1)
    assert not np.any((abs(v-fit['source']).max(1)>1e-6)&~zone)
    f=fit['faces']
    f=f[zone[f].any(1)]
    def normals(v):
        a,b,c=v[f].transpose(1,0,2)
        return np.cross(b-a,c-a)
    old,n=normals(fit['source']),normals(v)
    print('old to new normal dot nonpositive',sum((n*old).sum(1)<=0))
    seq=np.fromfile(app/'contacts.raw','<f4').reshape(26,2,len(v),3)[:,1]
    if (app/'sweep.raw').exists():seq=np.concatenate([seq,np.fromfile(app/'sweep.raw','<f4').reshape(-1,len(v),3)])
    ns=np.stack([normals(t) for t in seq])
    print('frames, faces, nonpositive vs neutral, min area ratio',len(ns),len(f),((ns*n).sum(2)<=0).sum(),(np.linalg.norm(ns,axis=2)/np.linalg.norm(n,axis=1)).min())
    reg=json.loads((app/'registry.json').read_text())['points']
    for points in [fit['source'],v]:
        pos=lambda j:points[reg[j]['packed']]
        print('ala below center',np.round([pos(148)[1]-pos(j)[1] for j in (72,456)],3))
        print('rim span x',np.round([abs(pos(i)[0]-pos(j)[0]) for i,j in [(213,216),(584,587)]],3))
if __name__=='__main__':measure(Path(sys.argv[1]))
