"""Verify bitwise identity of the evaluated eye geometry across both builds."""
from pathlib import Path
import sys,numpy as np,json
a,b=map(Path,sys.argv[1:])
m=np.fromfile(b/'regions.bin','u1',offset=32)
raw=(b/'YA14.bin').read_bytes()
n,q,_,l=np.frombuffer(raw,'<i4',4)
eyes=np.frombuffer(raw,'<i4',n,16+16*q+4*l)
for name in ('contacts','dense','sweep'):
    def read(p):return np.fromfile(p/(name+'.raw'),'<f4').reshape(-1,len(m),3)
    before,after=read(a),read(b)
    ids=(eyes>0)|((m&6)>0)
    assert np.array_equal(before[:,ids].view('u4'),after[:,ids].view('u4'))
    print(name,len(after),'unchanged ocular vertices',ids.sum())
    if name=='dense':
        v=after[0]
        for sign in [1,-1]:
            p=v[(eyes>0)&(sign*v[:,0]>0)].astype(float)
            p=p[p[:,2]<=p[:,2].mean()+3]
            t=np.linalg.lstsq(np.c_[2*p,np.ones(len(p))],(p*p).sum(1),rcond=None)[0]
            print('posterior fit',sign,t[:3],np.sqrt(t[3]+t[:3]@t[:3]))
        for item in json.loads((b/'socket.json').read_text())['chart']:
            r=np.array(item[4])[:2]
            u,l=after[100,r[:,2:16]],after[100,r[:,38:24:-1]]
            d=np.linalg.norm(u-l,axis=2)
            print('band node separation',d.min(),d.max())
            assert np.all((d>0)&(d<.0001))
