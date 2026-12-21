"""Study: local shape correction of ADH contact output. Preserve globe and contact rows."""
import sys,json
from pathlib import Path
import numpy as np
from collections import defaultdict
def strips(root):
    raw=(root/'YA14.bin').read_bytes()
    n,m=np.frombuffer(raw,'<i4',2)
    q=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
    adj=defaultdict(set)
    for a,b in zip(q.ravel(),np.roll(q,1,1).ravel()):
        adj[a].add(b);adj[b].add(a)
    for side,(rows,_,_,_,bands) in zip([1,-1],json.loads((root/'socket.json').read_text())['chart']):
        rings=[np.array(row)[side*np.arange(40)] for row in [rows[0]]+bands]
        for _ in range(6):
            prev,row=rings[-2:]
            new=[]
            for j,i in enumerate(row):
                opts=adj[i]-{prev[j],row[j-1],row[(j+1)%40]}
                new.append(next(iter(opts)) if len(adj[i])==4 and len(opts)==1 else -1)
            rings.append(np.array(new))
        yield side,np.array(rings),np.array(rows)[:,side*np.arange(40)]
def volume(p):
    p=p-p.mean((1,2),keepdims=True)
    def det(a,b,c):
        return np.einsum('...i,...i->...',np.cross(a,b),c).reshape(len(p),-1).sum(1)
    q=np.roll(p,1,axis=1)
    a,b,c,d=q[:,:,:-1],q[:,:,1:],p[:,:,1:],p[:,:,:-1]
    vol=det(a,b,c)+det(a,c,d)
    for j,orient in [(0,1),(-1,-1)]:
        vol+=orient*det(p[:,0:1,j],p[:,1:-1,j],p[:,2:,j])
    return vol/6
def terms(p):
    return np.stack([np.linalg.norm(p[:,4]-p[:,0],axis=2).mean(1),volume(p)],1)
def correct(v,r,amount):
    # Correct the same strips on both sides without moving the contact band.
    for sign,profile in [(1,[.52,1.48,2.68,2.55,1.48,.61]),(-1,[1.36,3.12,3.25,2.1,.99,.32])]:
        ix=r[:6,sign*np.arange(6,13)]
        assert ix.min()>=0
        p=v[:,ix].astype(float)
        neutral=terms(p[:1])
        if abs(neutral[0,1])<1:raise ValueError('invalid reference volume')
        target=np.array(profile)[None,:3]*amount[:,None]
        x=np.column_stack([target,np.zeros_like(amount),np.zeros_like(amount)])
        weights=np.array([.42,.95,1.1,.85,1.3] if sign==1 else [.42,.95,1.1,.4,.65])
        prior=x.copy()
        def deformed(x):
            q=p.copy()
            q[:,3:6,:,2]+=x[:,:3,None]
            q[:,4:6,:,1]+=x[:,3:,None]*sign
            return q
        for _ in range(10):
            val=terms(deformed(x))/neutral
            J=np.stack([(terms(deformed(x+h))/neutral-val)*100 for h in np.eye(5)*.01],2)
            J*=weights
            rhs=(1-val)+np.einsum('ijk,ik->ij',J,(x-prior)/weights)
            dx=np.linalg.solve(J@J.transpose(0,2,1)+np.eye(2)*(.009 if sign==1 else .019),rhs[:,:,None])
            xp=prior+weights*(J.transpose(0,2,1)@dx)[:,:,0]
            xp=np.clip(xp,[-.3,-1.05,-.75,-1.1,-1.5],[1.9,4.5,4.7,1,1.2])
            x+=.32*(xp-x)
        x*=np.minimum(1,amount[:,None]*38)
        z=np.column_stack([x[:,:3],amount[:,None]*profile[3:]+(x[:,2:3]-target[:,2:3])*[.75,.4,.12]])
        y=np.column_stack([amount*0,x[:,3:],x[:,4:5]*[.7,.35,.1]])
        for k in range(3,9):
            for j in range(3,15):
                i=r[k,sign*j]
                if i<0:continue
                fall=min(1.,(j-2)/4.,(15-j)/3. if sign>0 else (14-j)/4.)
                w=fall*fall*(3-2*fall)
                v[:,i,2]+=w*z[:,k-3]
                v[:,i,1]+=w*y[:,k-3]*sign
if __name__=='__main__':
    src,root=map(Path,sys.argv[1:3])
    gain=float(sys.argv[3])
    n=(root/'regions.bin').stat().st_size-32
    rig=list(strips(root))
    for name in ['contacts','sweep','dense']:
        v=np.fromfile(src/(name+'.raw'),'<f4').reshape(-1,n,3)
        state=np.zeros(26);state[[1,11,24]]=1
        if name=='contacts':a=state;target=v[1::2]
        elif name=='dense':a=np.tile(np.linspace(0,1,101),3);target=v
        else:
            a=np.linspace(state[:24],np.roll(state[:24],-1),11).T.ravel()
            target=v
        for _,r,_ in rig:correct(target,r,gain*a*a*(3-2*a))
        v.tofile(root/(name+'.raw'))
