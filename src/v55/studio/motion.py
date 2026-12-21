from pathlib import Path
import sys,numpy as np,csv
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v48/studio'))
from support import strips
root,out=map(Path,sys.argv[1:])
study=np.load(out/'study.npz')
old,new,mm=[study[k] for k in ('before','after','mm')]
assert np.array_equal(old[0],new[0])
with (out/'motion.csv').open('w',newline='') as fh:
    writer=csv.writer(fh)
    writer.writerow(['series','region','step_max_mm','accel_max_mm','worst_frame','worst_vertex'])
    for side,r,_ in strips(root):
        for j in (1,2):
            def gap(seq):return seq[:,r[j,1:20]]-seq[:,r[j,-np.arange(1,20)]]
            np.testing.assert_allclose(gap(old),gap(new),atol=1e-8)
            print('closed paired max',side,j,np.linalg.norm(gap(new)[-1],axis=1).max()*mm)
        for name,part in [('inner',range(14,21)),('central',range(6,14)),('outer',range(6))]:
            ix=r[:,np.r_[list(part),-np.array(list(part))]]
            ix=np.unique(ix[ix>=0])
            for key,a in [('before',old),('after',new),('correction',new-old)]:
                delta=np.diff(a[:,ix],axis=0)*mm
                change=np.linalg.norm(np.diff(delta,axis=0),axis=2)
                i,j=np.unravel_index(change.argmax(),change.shape)
                writer.writerow([key,str(side)+name,np.linalg.norm(delta,axis=2).max(),change.max(),i+1,ix[j]])
# Inspect 3D turning angles along upper and lower meridians.
with (out/'turn.csv').open('w',newline='') as fh:
    writer=csv.writer(fh)
    writer.writerow(['version','phase','side','lid','median_deg','p95_deg','max_deg'])
    for version in [54,55]:
        seq=np.load(out.parent/('v%d'%version)/'study.npz')['after']
        for side,r,_ in strips(root):
            for sign in [1,-1]:
                ix=r[2:,sign*np.arange(5,14)]
                keep=(ix[:-2]>=0)&(ix[1:-1]>=0)&(ix[2:]>=0)
                for k,a in enumerate(seq):
                    e=np.diff(a[ix],axis=0)
                    e/=np.maximum(np.linalg.norm(e,axis=-1,keepdims=True),1e-9)
                    ang=np.rad2deg(np.arccos(np.clip((e[1:]*e[:-1]).sum(-1)[keep],-1,1)))
                    writer.writerow([version,k,side,sign,*np.percentile(ang,[50,95,100])])
                    if k==100:print(version,side,sign,np.percentile(ang,[50,95,100]).round(1))
