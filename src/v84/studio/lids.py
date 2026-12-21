"""Turn the paired margin and surrounding support strips at each canthus."""
from pathlib import Path
import sys
import numpy as np

def adjust(data,strength):
    p=data['world_mm']
    n=int(data['counts'][0])
    q=p.copy()
    if not 0 < strength <= 1: raise ValueError('Gain')
    for grid in data['charts']:
        tip=p[grid[0,-1]]
        sign=np.sign(tip[0])
        x,y,z=((p[:n]-tip)*[sign,1,1]).T
        # Two bounded shears share a smooth compact envelope.
        w=strength*(.81 if sign<0 else 1.)*np.exp(-((x/3.95)**2+(y/2.25)**2+(z/5.9)**2))
        w*=np.clip((4.2-z)/2.4,0.,1.)**2*(3-2*np.clip((4.2-z)/2.4,0.,1.))
        w[w<1.e-6]=0.
        dy=w*(.226*np.tanh(x/.34)+.058*x*np.exp(-(x/1.75)**2))
        dx=.245*w*np.tanh(y/.24)-.09*w*np.tanh(z/.34)
        q[:n,1]+=dy
        q[:n,0]+=sign*dx
        # Ease the small secondary reversal on the nasal upper edge.
        a,b,c=((p[:n]-p[grid[0,0]])*[sign,1,1]).T
        f=np.exp(-((a-.5)/.32)**2-(b/.36)**2-(c/.48)**2)
        f[f<1.e-6]=0.
        if sign<0: q[:n,1]-=.084*strength*f*a
        lo=next(r[0] for r in data['lower'] if sign*p[r[0,0],0]>0)
        # A local vertical correction only where the nasal lower rim reverses.
        if p[lo[9],1]>p[lo[8],1]:
            center=p[lo[9]]
            rel=(p[:n]-center)*[sign,1,1]
            rho=np.sum((rel/[.62,.24,.65])**2,axis=1)
            q[:n,1]-=strength*.106*rel[:,0]*np.exp(-rho)*np.clip((a-.15)/.35,0,1)
    u,v=data['contact']
    if np.max(np.linalg.norm(q[u]-q[v],axis=1))>1.e-5: raise ValueError('Open seam')
    lock=np.r_[data['charts'][:,0,[0,-1]].ravel(),data['extra'].ravel()]
    if not np.array_equal(p[lock],q[lock]): raise ValueError('Anchor drift')
    data['fit']+=(q-p)/data['mm']
    data['world_mm']=q
    print('peak',np.linalg.norm(q-p,axis=1).max())
    for name in ['charts','lower']:
        for g in data[name][:,0]:
            print(name,'last dx/dy',np.round(np.diff(abs(q[g[-5:],0])),3),
                  np.round(np.diff(q[g[-5:],1]),3),'turns',np.flatnonzero(np.diff(np.sign(np.diff(q[g,1]))))+1)

if __name__=='__main__':
    with np.load(sys.argv[1],allow_pickle=False) as f: d=dict(f)
    adjust(d,float(sys.argv[3]))
    with Path(sys.argv[2]).open('xb') as f: np.savez(f,**d)








