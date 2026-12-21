"""Run from the audit output directory with the trusted runtime directory as argument."""
import ctypes as c
from pathlib import Path
import sys
import numpy as np

d = np.genfromtxt('drag.csv', names=True, delimiter=',')
for yaw in [0, 45, -45, 90]:
    for steps in [1, 8]:
        r = d[(d['yaw']==yaw) & (d['steps']==steps)]
        print(yaw, steps, len(r), 'pass', sum(r['error']<=2), 'under1', sum(np.hypot(r['dx'],r['dy'])<1),
              'other>=4',sum(r['otherMax']>=4))
        if yaw==0 and steps==8:
            for i in [0, 4, 6, 10, 11, 19, 24]:
                print(i, np.round(np.stack([r[k][r['id']==i] for k in ['dx','dy','otherMax','otherId']],1),2).tolist())

path = Path(sys.argv[1]).resolve()
raw = (path/'YA14.bin').read_bytes()
lib = c.CDLL(str(path/'AsrCore.dll'))
lib.asr_create.argtypes = [c.c_char_p,c.c_uint64]
lib.asr_create.restype = c.c_void_p
lib.asr_destroy.argtypes = [c.c_void_p]
lib.asr_destroy.restype = None
lib.asr_evaluate.argtypes = [c.c_void_p,c.c_void_p,c.c_uint32,c.c_void_p,c.c_uint32]
h = lib.asr_create(raw,len(raw))
if not h:
    raise ValueError('asset rejected')
n,m,k,l = map(int,np.frombuffer(raw,'<i4',4))
q = np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
t = q[:,[0,1,2,0,2,3]].reshape(-1,3)
marks = np.frombuffer(raw,'<i4',l,16+16*m)
poses = np.fromfile('poses.bin','<f4').reshape(24,184)
a = poses[0]
def evaluate(p):
    v = np.empty((n,3),'f')
    if not lib.asr_evaluate(h,p.ctypes.data,184,v.ctypes.data,v.size) or not np.isfinite(v).all():
        raise ValueError('invalid pose')
    return v
def normals(v):
    x,y,z = v[t].transpose(1,0,2)
    return np.cross(y-x,z-x)
base = evaluate(a)
ref = normals(base)
area = np.linalg.norm(ref,axis=1)
print('base degenerate',sum(area<=1e-8))
rows = []
def measure(group,i,p):
    v = evaluate(p)
    f = normals(v)
    rows.append((group,i,int(sum((f*ref).sum(1)<0)),int(sum(np.linalg.norm(f,axis=1)<.1*area))))
    return v
try:
    mesh = np.stack([measure('pose',i,p) for i,p in enumerate(poses)])
    np.savez('local.npz',mesh=mesh,t=t,q=q)
    ids = list(range(12))+list(range(159,184))
    basis = []
    for i in ids:
        for s in [-1,1]:
            if a[i]==1 and s==1:
                continue
            p = a.copy()
            p[i] += s
            v = measure('single',f'{i}/{s}',p)
            if s==-1:
                basis.append(base-v)
    b = np.stack(basis).astype(float)
    def rank(x):
        sv = np.linalg.svd(x.reshape(len(ids),-1),compute_uv=False)
        return sum(sv>1e-4*sv[0])
    print('rank full/front',rank(b),rank(b[:,marks,:2]))
    rng = np.random.default_rng(19)
    samples = rng.uniform(-1,1,(128,len(ids)))
    for strength in [.25,.5,1]:
        for i,s in enumerate(samples):
            p = a.copy()
            p[ids] = s*strength
            if a[183]==1:
                p[183]=1
            measure(str(strength),i,p)
    import csv
    with open('quality.csv','x',newline='') as f:
        w = csv.writer(f)
        w.writerow(['group','case','normalOver90','areaBelow10Percent'])
        w.writerows(rows)
    for group in dict.fromkeys(r[0] for r in rows):
        z = np.array([r[2:] for r in rows if r[0]==group])
        print(group,len(z),'affected', (z>0).sum(0),'median',np.median(z,0),'max',z.max(0))
finally:
    lib.asr_destroy(h)
