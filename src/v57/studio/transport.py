from pathlib import Path
import sys,numpy as np,csv
from mathutils.bvhtree import BVHTree
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v48/studio'))
from support import strips
root,out=map(Path,sys.argv[-2:])
a=np.load(out.parent/'v56/study.npz')
ids=np.load(out.parent/'v56/indices.npz')
seq,trial,f,q,mm=[a[k] for k in ('before','after','f','q','mm')]
rings=list(strips(root))
j=np.r_[1:16,-15:0]
back=np.concatenate([r[1,j] for _,r,_ in rings])
front=np.concatenate([r[2,j] for _,r,_ in rings])
fixed=np.unique(ids['eye'])
n=len(seq[0])
edges=np.column_stack((q.ravel(),np.roll(q,1,axis=1).ravel()))
edges=np.concatenate((edges,edges[:,::-1]))
idx=np.union1d(ids['liner'],back)
ball=BVHTree.FromPolygons(seq[0].tolist(),ids['eye'].tolist(),all_triangles=True)
assert np.array_equal(seq[:,fixed],np.broadcast_to(seq[0,fixed],seq[:,fixed].shape))
def solve(v,t):
    # Invert vertex-to-triangle clearance along depth, preserving the frontal projection.
    active=np.flatnonzero(t[:,1]!=v[:,1])
    d=np.zeros(n)
    if not len(active):return t.copy()
    anchors=np.intersect1d(active,idx)
    for i in anchors:
        p=t[i].copy()
        goal=ball.find_nearest(v[i])[3]
        for _ in range(6):
            hit,_,_,dist=ball.find_nearest(p)
            slope=(p[2]-hit.z)/max(dist,1e-8)
            if slope<.28 or abs(dist-goal)<1e-6:break
            p[2]-=np.clip((dist-goal)/slope,-.5,.5)
        d[i]=p[2]-t[i,2]
    # Couple margins progressively at the end of the blink.
    for _,r,_ in rings:
        u,l=r[1,1:16],r[1,-np.arange(1,16)]
        w=np.clip(1-np.linalg.norm(v[u]-v[l],axis=1)/2,0,1)
        w=w*w*(3-2*w)
        avg=(d[u]+d[l])*.5
        d[u]+=w*(avg-d[u])
        d[l]+=w*(avg-d[l])
    # Independent rounded anterior support, bounded by the actual additional
    # posterior travel. Apply the same increment to both contact partners.
    recession=np.maximum(0.,-d[back]).reshape(2,2,15)
    bump=np.minimum(.95,1.7*recession.mean(1))
    d[front]=d[back]+np.repeat(bump[:,None,:],2,axis=1).ravel()
    free=np.setdiff1d(active,np.r_[anchors,front,fixed])
    i,h=edges[np.isin(edges[:,0],free)].T
    weights=1/np.maximum(.12,np.linalg.norm(v[i]-v[h],axis=1))
    den=np.bincount(i,weights,minlength=n)+.04
    for _ in range(18):
        d[free]=(np.bincount(i,weights*d[h],minlength=n)/den)[free]
    b=t.copy()
    b[:,2]+=d
    assert np.array_equal(b[fixed],v[fixed])
    assert np.max(np.linalg.norm((b[front]-b[back])-(v[front]-v[back]),axis=1))<=.950001
    return b
after=np.array([solve(v,t) for v,t in zip(seq,trial)])
np.savez(out/'study.npz',before=seq,after=after,f=f,q=q,mm=mm)
with (out/'clearance.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['phase','version','zone','min_mm','median_mm','max_mm','mae_vs55','max_abs_vs55'])
    for k in range(len(seq)):
        for zone,ix in [('back',ids['back']),('lower',back.reshape(2,-1)[:,15:].ravel()),('liner',ids['liner'])]:
            for ver,x in [(55,seq[k]),(56,trial[k]),(57,after[k])]:
                dist=np.array([ball.find_nearest(p)[3]*mm for p in x[ix]])
                if ver==55:base=dist
                diff=np.abs(dist-base)
                writer.writerow([k,ver,zone,dist.min(),np.median(dist),dist.max(),diff.mean(),diff.max()])
                if k==100:print(ver,zone,np.round([np.median(dist),diff.mean(),diff.max()],5))
