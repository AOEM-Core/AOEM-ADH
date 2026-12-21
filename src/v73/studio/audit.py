"""Check a static arc edit where both contact rows are allowed to travel."""
from pathlib import Path
import json
import sys
import tempfile
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v71/studio'))
from check import bvh,check,delta,dot,stats

EPS_MM = 1.e-5
SHRINK = 1.e-4


def segment_hits(a,b):
    """Intersect the three closed edges in a against b (double precision)."""
    e,f=b[:,1]-b[:,0],b[:,2]-b[:,0]
    n=np.cross(e,f)
    area=np.linalg.norm(n,axis=1)
    unit=n/np.where(area>0,area,1.)[:,None]
    for i in range(3):
        o=a[:,i]
        d=a[:,(i+1)%3]-o
        h=np.cross(d,f)
        det=dot(e,h)
        keep=abs(det)>1.e-13*np.linalg.norm(d,axis=1)*area
        inv=np.divide(1.,det,out=np.zeros_like(det),where=keep)
        s=o-b[:,0]
        flat=(~keep)&(area>0)&(abs(dot(s,unit))<=1.e-11)
        q=np.cross(s,e)
        u,v,t=dot(s,h)*inv,dot(d,q)*inv,dot(f,q)*inv
        eps=1.e-10
        keep&=(u>=-eps)&(v>=-eps)&(u+v<=1+eps)&(t>=-eps)&(t<=1+eps)
        yield keep,o+d*t[:,None]
        if not flat.any():
            continue
        # Blender BVH may ignore coplanar overlaps. Clip a coplanar edge
        # against the three inward half planes and check both endpoints.
        lo,hi=np.zeros(len(a)),np.ones(len(a))
        for j in range(3):
            inward=np.cross(unit,b[:,(j+1)%3]-b[:,j])
            base=dot(inward,o-b[:,j])
            slope=dot(inward,d)
            bound=np.divide(-base,slope,out=np.zeros_like(base),where=slope!=0)
            lo=np.where(slope>0,np.maximum(lo,bound),lo)
            hi=np.where(slope<0,np.minimum(hi,bound),hi)
            flat&=((slope!=0)|(base>=-1.e-13))&(lo<=hi+eps)
        yield flat.copy(),o+d*lo[:,None]
        yield flat.copy(),o+d*hi[:,None]


def seam_stars(tri,high,low):
    # Also test nonadjacent faces incident to paired indices that float BVH
    # might miss. These faces need not meet if a microscopic gap exists.
    faces={}
    mask=np.zeros(int(tri.max())+1,bool)
    mask[high]=mask[low]=True
    for i,j in zip(*np.nonzero(mask[tri])):
        faces.setdefault(tri[i,j],[]).append(int(i))
    return {(min(i,j),max(i,j)) for a,b in zip(high,low)
            for i in faces[a] for j in faces[b] if not (tri[i,:,None]==tri[j]).any()}


def classify(p,tri,contact,stars):
    tree=bvh(p,tri)
    ia,ib=np.asarray(tree.overlap(tree),dtype=np.int64).reshape(-1,2).T
    keep=(ia<ib)
    a,b=ia[keep],ib[keep]
    separate=~(tri[a,:,None]==tri[b,None,:]).any(axis=(1,2))
    raw=set(zip(a[separate].tolist(),b[separate].tolist()))
    pairs=sorted(raw|stars)
    x,y=np.asarray(pairs,dtype=np.int64).reshape(-1,2).T
    high,low=contact
    m=np.arange(len(p))
    m[low]=high
    same=(m[tri[x,:,None]]==m[tri[y,None,:]]).any(axis=2)
    count=same.sum(axis=1)
    bad=(count<1)|(count>2)
    # For every paired hit the only allowed locus is the actual midpoint
    # of a paired vertex, or the segment through two such midpoints.
    mid=p.copy()
    mid[high]=mid[low]=(p[high]+p[low])*.5
    o=mid[tri[x,same.argmax(axis=1)]]
    d=mid[tri[x,2-same[:,::-1].argmax(axis=1)]]-o
    dd=dot(d,d)
    A,B=p[tri[x]],p[tri[y]]
    residual=np.zeros(len(x))
    active=np.zeros(len(x),bool)
    for a,b in ((A,B),(B,A)):
        for hit,r in segment_hits(a,b):
            hit&=~bad
            active|=hit
            t=np.divide(dot(r-o,d),dd,out=np.zeros_like(dd),where=dd>0).clip(0,1)
            dist=np.linalg.norm(r-o-t[:,None]*d,axis=1)
            residual[hit]=np.maximum(residual[hit],dist[hit])
    # Secondary BVH test for transverse interior overlap. Keep the
    # original indices of each pair when testing its shrunken geometry.
    K=np.concatenate([A,B])
    move=(K.mean(axis=1,keepdims=True)-K)*SHRINK
    cut=bvh((K+move).reshape(-1,3),np.arange(K.size//3).reshape(-1,3))
    hits=set(cut.overlap(cut))
    inset=np.array([(i,i+len(x)) in hits for i in range(len(x))],bool)
    unsafe=bad|inset|(residual>EPS_MM)
    report=dict(raw_pairs=len(raw),unrelated_or_duplicate=int(bad.sum()),
                seam_stars=len(stars),double_precision_hits=int(active.sum()),
                contact_residual_max_mm=float(residual.max(initial=0.)),
                residual_exceeded=int((residual>EPS_MM).sum()),
                inset_hits=int(inset.sum()),inset_max_mm=float(np.linalg.norm(move,axis=2).max(initial=0.)),
                unsafe_pairs=int(unsafe.sum()),
                unsafe_examples=[pairs[i] for i in np.flatnonzero(unsafe)[:5]])
    return report,raw


def check_full(src,dst,contact):
    q=dst['q']
    tri=q[:,[0,1,2,0,2,3]].reshape(-1,3)
    stars=seam_stars(tri,*contact)
    # Use exactly the same origin as the changed-region BVH.
    origin=src['fit'][np.unique(src['extra'])].mean(axis=0)
    def points(data):
        return (data['fit'].astype(np.float64)-origin)*float(data['mm'])
    before,raw0=classify(points(src),tri,contact,stars)
    after,raw1=classify(points(dst),tri,contact,stars)
    return dict(raw=delta(raw0,raw1),tolerance_mm=EPS_MM,inset_fraction=SHRINK,
                before=before,after=after)



def audit(parent,reference,trial):
    with np.load(parent) as src, np.load(reference) as ref, np.load(trial) as dst:
        for k in ('extra','q','cage','counts','frame'):
            if not np.array_equal(ref[k],dst[k]) or not np.array_equal(src[k],dst[k]):
                raise ValueError('Topology or pose changed')
        for k in ('lower','charts','contact','rim_ids'):
            if not np.array_equal(ref[k],dst[k]):
                raise ValueError('Rim mapping changed')
        points = dst['world_mm']
        if not np.allclose((dst['fit']-dst['origin'])*dst['mm']+dst['tip'],points,rtol=0,atol=2.e-6):
            raise ValueError('Inconsistent model coordinates')
        if not np.array_equal(src['world_mm'][dst['counts'][0]:],points[dst['counts'][0]:]):
            raise ValueError('Globe moved')
        high,low = dst['contact']
        if np.unique(np.concatenate([high,low])).size!=2*len(high):
            raise ValueError('Welded contact')
        gap = np.linalg.norm(points[high]-points[low],axis=1)
        if gap.max()>1.e-5:
            raise ValueError('Open seam')
        # v71 expects immobile support rows whenever rim_ids is present.
        # This fit explicitly moves those rows. Call the geometry checks on
        # a scratch archive with only the geometry keys and report motion.
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'trial.npz'
            np.savez(path,**{k:dst[k] for k in ('fit','q','extra','cage','mm')})
            result=check(parent,path)
        result['whole_skin']=check_full(src,dst,(high,low))
        result.update(contact_gap_mm=stats(gap),separate_contact_pairs=len(high),
                      upper_contact_motion_mm=stats(np.linalg.norm(points[high]-ref['world_mm'][high],axis=1)),
                      upper_rim_motion_mm=stats(np.linalg.norm((points-ref['world_mm'])[ref['rim_ids']],axis=1)))
        print(json.dumps(result,indent=2,allow_nan=False))
        if result['whole_skin']['after']['unsafe_pairs']:
            raise ValueError('Unexpected skin intersection')
        if result['flipped_triangles'] or any(result[k]['added'] for k in
            ('degenerate_triangles','folded_quads',
             'skin_eye_pairs','inside_eye_vertices')):
            raise ValueError('Unsafe geometry')


if __name__=='__main__':
    audit(*sys.argv[sys.argv.index('--')+1:])
