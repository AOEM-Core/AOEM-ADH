"""Candidate files and independent native export check in a separate study folder."""
import numpy as np,json,sys,hashlib
from pathlib import Path
app,out=map(Path,sys.argv[1:3])
dest=out/'app'
assert app.resolve()!=dest.resolve()
a=np.load(out/'sweep.npz')
w,mm=a['weight'],a['mm']
def read(folder):return np.fromfile(folder/'dense.raw','<f4').reshape(3,101,len(w),3)
if '--check' in sys.argv:
    native=read(dest)
    assert np.isfinite(native).all()
    error=np.linalg.norm(native-read(app)-np.outer(w,[0,0,2/mm]),axis=-1)*mm
    print('max delta error mm',error.max(axis=(1,2)))
    print('core max',error[:,:,a['core']].max())
    np.savez(out/'evaluated.npz',**{k:a[k] for k in a.files},native=native)
else:
    for step in [0,.5,1,1.5,2]:
        doc=json.loads((app/'Characters/candidate.ya14').read_text())
        assert hashlib.sha256((dest/'YA14.bin').read_bytes()).hexdigest()==doc['Base']
        assert [r[0] for r in doc['Offsets']]==list(range(len(w)))
        for row,d in zip(doc['Offsets'],w*step/mm):row[3]+=d
        name='candidate' if step==2 else 'Study-'+str(step)
        with (dest/'Characters'/(name+'.ya14')).open('x') as fp:json.dump(doc,fp)
