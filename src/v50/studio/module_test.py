"""Isolated periorbital translation of evaluated arrays. No changes to the native solver."""
from perspective import *
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from PIL import Image
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v48/studio'))
from support import strips

def main(app,base,sel,old,out):
    v,skin,eye,g,group,ids=load(app,base,sel)
    mm=json.loads((old/'scale.json').read_text())['model_mm_per_u']
    raw=(app/'YA14.bin').read_bytes()
    n,m=np.frombuffer(raw,'<i4',2)
    q=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
    f=q[:,[0,1,2,0,2,3]].reshape(-1,3)
    edges=np.unique(np.sort(np.stack((q,np.roll(q,1,axis=1)),2).reshape(-1,2),axis=1),axis=0)
    core=g['eyes']|g['eye_sockets']
    for side,r,_ in strips(app):core[r[:5][r[:5]>=0]]=True
    core[np.unique(f[g['eye_sockets'][f].any(1)])]=True
    graph=coo_matrix((np.linalg.norm(v[edges[:,0]]-v[edges[:,1]],axis=1),edges.T),(n,n)).tocsr()
    def dist(mask):return dijkstra(graph,directed=False,indices=np.flatnonzero(mask),min_only=True)
    hold=np.zeros(n,bool)
    hold[ids[(ids>=0)&np.isin(group,['brows','nose','lips'])]]=True
    hold|=(abs(v[:,0])<7)|(v[:,1]<-49)|(v[:,1]>42)
    assert not (hold&core).any()
    near=dist(core);far=np.minimum(dist(hold),34.)
    t=far/(near+far)
    weight=t*t*(3-2*t)
    assert np.all(weight[core]==1) and np.all(weight[hold]==0)
    cams=list(csv.DictReader((out/'camera.csv').open()))
    obs={k:(uv,sig) for k,_,uv,sig in inputs(app,base,old)}
    chart=json.loads((app/'socket.json').read_text())['chart']
    rim=(ids>=0)&np.isin(ids,np.concatenate([ch[4][2] for ch in chart]))
    assert np.all(weight[ids[rim]]==1)
    seq=np.fromfile(app/'dense.raw','<f4').reshape(3,101,n,3)[0].astype(float)
    changed=f[(weight[f].max(1)-weight[f].min(1))>0]
    def normals(arr):
        a,b,c=arr[:,changed].transpose(2,0,1,3)
        return np.cross(b-a,c-a)
    ref=normals(seq)
    with (out/'geometry.csv').open('w',newline='') as log:
        w=csv.writer(log);w.writerow('offset_mm min_cos min_area_ratio max_area_ratio cameras view side ring rim brow mean'.split())
        for step in [0,.5,1,1.5,2]:
            delta=np.zeros_like(v);delta[:,2]=step/mm*weight
            new=seq+delta
            ns=normals(new)
            ratio=np.linalg.norm(ns,axis=2)/np.linalg.norm(ref,axis=2)
            cos=(ref*ns).sum(2)/(np.linalg.norm(ref,axis=2)*np.linalg.norm(ns,axis=2))
            print(step,changed.shape,cos.min(),ratio.min(),ratio.max())
            for row in cams:
                k=row['view']
                if k[:2]!='01' and k[-2:] not in ('04','06'):continue
                c=np.array([float(row[x]) for x in ('cx','cy','scale','yaw','pitch','roll')])
                uv,sig=obs[k];d=float(row['mm'])
                err=camera(new[0,ids],c,mm/d if d else 0)[:,:2]-uv
                for side,sign in [('L',1),('R',-1)]:
                    if sign*c[3]>60:continue
                    vals=[np.linalg.norm(err[mask&(sig<4)&(sign*v[ids,0]>0)].mean(0)) for mask in [group=='globe',rim,group=='brows']]
                    w.writerow([step,cos.min(),ratio.min(),ratio.max(),d,k,side,*vals,np.mean(vals)])
    np.savez(out/'sweep.npz',v=seq,f=f,q=q,weight=weight,mm=mm,core=core,hold=hold)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
