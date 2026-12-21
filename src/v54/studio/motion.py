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
