"""Publish a complete local static snapshot to the matching ASR Studio build."""
from pathlib import Path
import hashlib,os,sys,tempfile
import numpy as np
app,study,label=sys.argv[1:4]
app=Path(app)
baseline='--baseline' in sys.argv[4:]
dest=app/('baseline.asrm' if baseline else 'live.asrm')
with np.load(study,allow_pickle=False) as values:
    q=values['q'].astype('<i4')
    v=values['original' if baseline else 'fit'].astype('<f4')
with (app/'YA14.bin').open('rb') as fp:
    n,m=np.fromfile(fp,dtype='<i4',count=2)
    fp.seek(16)
    indices=np.fromfile(fp,dtype='<i4',count=4*m)
if q.shape!=(m,4) or not np.array_equal(q.ravel(),indices):raise ValueError('topology mismatch')
if v.shape!=(n,3) or not np.isfinite(v).all() or abs(v).max()>2000:raise ValueError('invalid mesh')
if not (label.isascii() and label.isprintable() and 0<len(label)<=32):raise ValueError('invalid label')
def digest(b):return hashlib.sha256(b).digest()
payload=v.tobytes()
data=label.encode().ljust(32)+digest(indices.tobytes())+digest(payload)+payload
with tempfile.NamedTemporaryFile(dir=app,delete=False) as tmp:
    tmp.write(data)
    tmp.flush()
    os.fsync(tmp.fileno())
try:
    os.replace(tmp.name,dest)
finally:
    Path(tmp.name).unlink(missing_ok=True)
print(label,digest(payload).hex()[:12])
