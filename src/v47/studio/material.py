"""Fixed material rim strips, same topology and caps at every sample."""
from support import *
from sections import measure,distance
import csv
def volume(pts):
    # Ring 0 to 5, close over the same material chord and cap the ends.
    p=pts-pts.mean((0,1))
    triangles=[]
    def quad(a,b,c,d):triangles.extend([(a,b,c),(a,c,d)])
    for k in range(len(p)):
        for j in range(p.shape[1]-1):
            quad(p[k-1,j],p[k-1,j+1],p[k,j+1],p[k,j])
    for k in range(2,len(p)):
        triangles.extend([(p[0,0],p[k-1,0],p[k,0]),(p[0,-1],p[k,-1],p[k-1,-1])])
    a,b,c=np.array(triangles).transpose(1,0,2)
    return np.einsum('ij,ij->',np.cross(a,b),c)/6
def curvature(a):
    u,v=np.diff(a,axis=0)
    return 2*np.linalg.norm(np.cross(u,v))/np.linalg.norm(u)/np.linalg.norm(v)/np.linalg.norm(u+v)
def stats(v,r,sign):
    ids=r[:6,sign*np.arange(6,13)]
    assert ids.min()>=0
    p=v[ids]
    chord=np.linalg.norm(p[4]-p[0],axis=1)
    a,b=p[[2,5],3]
    c=v[r[7,sign*10]]
    # Surface bow in sagittal projection above a straight chord.
    bow=b[2]-a[2]-(b[1]-a[1])*(c[2]-a[2])/(c[1]-a[1])
    return np.array([chord.mean(),abs(volume(p)),bow,curvature(v[r[2,sign*np.array([1,2,3])]]),curvature(v[r[2,sign*np.array([14,15,16])]])])
from sections import root,out,n
with (out/'material.csv').open('w',newline='') as file:
    writer=csv.writer(file)
    writer.writerow('build eye lid percent chord chord_pct capped_volume volume_pct bow outer_curvature inner_curvature eye_gap band_width inner_wall_eye_gap'.split())
    for sign,r,_ in strips(root):
        for folder in [Path(sys.argv[6]),root]:
            seq=np.fromfile(folder/'dense.raw','f').reshape(3,101,n,3)[0].astype(float)
            for direction in [1,-1]:
                arr=np.array([stats(v,r,direction) for v in seq])
                pct=(arr/arr[0]-1)*100
                print(folder.name,sign,direction,'open',arr[0,:3].round(2),'closed',arr[-1,:3].round(2),'pct',pct[-1,:2].round(1))
                for i,(a,p) in enumerate(zip(arr,pct)):
                    t=None
                    if i%25==0:
                        eye,lids,t=measure(seq[i],44.501227 if sign==1 else -45.264246)
                        wall=distance(lids[0 if direction==1 else 1][1],eye)
                    writer.writerow([folder.parent.name if folder==root else 'v46',sign,direction,i,a[0],p[0],a[1],p[1],*a[2:],t[2 if direction==1 else 5] if t else '',t[8] if t else '',wall if t else ''])
