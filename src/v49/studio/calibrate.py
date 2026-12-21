"""Re-estimate weak-perspective cameras without any eye target. Read-only mesh."""
import numpy as np
from scipy.optimize import least_squares
from pathlib import Path
import json,sys,csv

def matrix(yaw,pitch,roll):
    a,b,c=np.deg2rad([yaw,pitch,roll])
    ca,cb,cc=np.cos([a,b,c]);sa,sb,sc=np.sin([a,b,c])
    return np.array([[cc,-sc,0],[sc,cc,0],[0,0,1.]])@np.array([[1,0,0],[0,cb,-sb],[0,sb,cb]])@np.array([[ca,0,sa],[0,1,0],[-sa,0,ca]])

def project(v,cam):
    x,y,k,*ang=cam
    return (v@matrix(*ang).T)*[k,-k,1]+[x,y,0]

def visible(p,f,ids):
    tri=p[f];a,b,h=tri.transpose(1,0,2);b=b-a;h=h-a
    det=b[:,0]*h[:,1]-b[:,1]*h[:,0]
    low=tri.min(1);high=tri.max(1)
    keep=np.zeros(len(ids),bool)
    for j,i in enumerate(ids):
        if i<0:continue
        X,Y,Z=p[i]
        t=np.where((low[:,0]<=X)&(high[:,0]>=X)&(low[:,1]<=Y)&(high[:,1]>=Y)&(high[:,2]>Z+.1)&(abs(det)>1e-10))[0]
        dx,dy=X-a[t,0],Y-a[t,1]
        u=(dx*h[t,1]-dy*h[t,0])/det[t];l=(dy*b[t,0]-dx*b[t,1])/det[t]
        keep[j]=not np.any((u>=-1e-7)&(l>=-1e-7)&(u+l<=1.0000001)&(a[t,2]+u*b[t,2]+l*h[t,2]>Z+.1))
    return keep

def fit(start,p,uv,groups,idx,mode):
    # Balance anatomical regions. Robust reweighting acts on each 2D pair.
    g=groups[idx];xyz=p[idx];target=uv[idx]
    assert not np.isin(g,['globe','brows','eyes']).any() and len(g)>20
    counts=np.unique(g,return_inverse=True,return_counts=True)
    w=np.sqrt(len(g)/len(counts[0])/counts[2][counts[1]])
    def unpack(t):return np.r_[t,start[len(t):]]
    def residual(t):return project(xyz,unpack(t))[:,:2]-target
    scale=start[2]
    d={ 'pan':2,'fixed':3,'free':6 }[mode]
    span=np.array([60,60,.28*scale,22,15,12])[:d]
    t=start[:d]
    for _ in range(5):
        weight=w/np.sqrt(np.maximum(1,np.linalg.norm(residual(t),axis=1)/(3*scale)))
        t=least_squares(lambda x:(residual(x)*weight[:,None]).ravel(),t,
            bounds=(start[:d]-span,start[:d]+span),max_nfev=35).x
    return unpack(t)

def load(app,base,sel):
    raw=(app/'YA14.bin').read_bytes()
    n,m=np.frombuffer(raw,'<i4',2)
    q=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
    f=q[:,[0,1,2,0,2,3]].reshape(-1,3)
    gnm=np.load(base/'gnm-v4/gnm_head.npz')
    mapping=np.load(sel)
    g=dict(zip(gnm['vertex_group_names'],gnm['vertex_groups'][:,mapping]>.5))
    reg=json.loads((app/'registry.json').read_text())['points'][:729]
    ids=np.array([r['packed'] for r in reg]);groups=np.array([r['group'] for r in reg])
    assert all(r['index']==i and (r['packed']<0 or mapping[r['packed']]==r['vertex']) for i,r in enumerate(reg))
    v=np.fromfile(app/'dense.raw','<f4').reshape(3,101,n,3)[0,0].astype(float)
    assert np.array_equal(v,np.fromfile(app/'contacts.raw','<f4').reshape(26,2,n,3)[0,1])
    skin=(np.fromfile(app/'regions.bin','u1',offset=32)[f]&1).all(1)
    socket=g['eye_sockets'][f].any(1)&~g['eyes'][f].any(1)&~skin
    globe=g['eye_exteriors'][f].all(1)
    return v,f[skin|socket],f[globe],g,groups,ids

def inputs(app,base,out):
    views={r['key']:[r[field] for field in ('cx','cy','span','yaw')] for r in json.loads((app/'references.json').read_text())}
    for k in ('07_01','07_02','07_03','07_04','07_06','02_01','02_02','02_03','02_04','02_06','01_01','01_02'):
        x,y,span,yaw=views[k]
        start=np.array([x,y,span/90,yaw,0.,0.])
        if k.startswith('01'):
            paths=sorted(out.glob(k+'_*.glr.npz'))
            assert len(paths)==3
            obs=[np.load(file) for file in paths]
            uv=np.median([o['uv'] for o in obs],axis=0)
            sig=np.max([o['sigma'].ravel() for o in obs],axis=0)
        else:
            obs=np.load(next(base.glob(k+'*.glr.npz')))
            uv=obs['uv'];sig=obs['sigma'].ravel()
        yield k,start,uv.astype(float),sig

def main(app,base,sel,out):
    v,skin,eye,g,groups,ids=load(app,base,sel)
    xyz=v[ids]
    x,y,z=xyz.T
    nonocular=np.isin(groups,['nose','cheeks','jaw','lips','ears','skull'])&~((abs(x)<84)&(abs(y)<45)&(z>-45))
    data={}
    with (out/'camera.csv').open('w',newline='') as c,(out/'region.csv').open('w',newline='') as rf:
        w=csv.writer(c);rw=csv.writer(rf)
        w.writerow('view mode n x y scale yaw pitch roll other_cv_mae other_cv_p95 eye_mae brow_mae'.split())
        rw.writerow('view mode region n median_dx median_dy mae p95'.split())
        for k,start,uv,sig in inputs(app,base,out):
            ok=(ids>=0)&(sig<4)&visible(project(v,start),skin,ids)
            sel0=nonocular&ok
            assert not (sel0&np.isin(groups,['eyes','brows','globe'])).any()
            # Disjoint test ids. All camera comparisons use the same frozen test mask.
            test=sel0&(np.arange(len(ids))%4==1)
            train=sel0&~test
            views={'prior':start}
            for mode in ('pan','fixed','free'):
                views[mode]=fit(start,xyz,uv,groups,train,mode)
            initial=train.copy()
            for _ in range(6):
                ii=np.flatnonzero(train)
                seen=visible(project(v,views['free']),skin,ids[ii])
                if seen.all():break
                train[ii[~seen]]=False
                for mode in ('pan','fixed','free'):
                    views[mode]=fit(start,xyz,uv,groups,train,mode)
            assert visible(project(v,views['free']),skin,ids[train]).all()
            trials={}
            for name in np.unique(groups[train]):
                trials[str(name)]=fit(start,xyz,uv,groups,train&(groups!=name),'free')
            data[k]=dict(cameras={m:a.tolist() for m,a in views.items()},omit={m:a.tolist() for m,a in trials.items()},
                         occluded=np.flatnonzero(initial&~train).tolist(),train=np.flatnonzero(train).tolist(),test=np.flatnonzero(test).tolist())
            for mode,cam in views.items():
                delta=project(xyz,cam)[:,:2]-uv
                err=np.linalg.norm(delta,axis=1)
                def val(name):
                    e=err[ok&(groups==name)]
                    return e.mean() if len(e) else ''
                w.writerow([k,mode,train.sum(),*cam,err[test].mean(),np.percentile(err[test],95),val('eyes'),val('brows')])
                for name in ['eyes','brows','nose','cheeks','ears','jaw','lips','skull']:
                    chosen=ok&(groups==name)
                    if chosen.any():
                        rw.writerow([k,mode,name,chosen.sum(),*np.median(delta[chosen],0),err[chosen].mean(),np.percentile(err[chosen],95)])
            print(k,train.sum(),test.sum(),views['free'].round(3))
    (out/'cameras.json').write_text(json.dumps(data,indent=1))
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
