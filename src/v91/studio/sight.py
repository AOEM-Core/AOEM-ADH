"""Measure occlusion on evaluated geometry, using common upper-rim projected stations."""
from pathlib import Path
import sys,json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v74/studio'))
from readback import geometry,bvh

def profile(data,yaws):
    p,t=geometry('Head')
    a,i=geometry('Eye.01')
    b,j=geometry('Eye.02')
    allp=np.vstack([p,a,b])
    if np.max(np.linalg.norm(allp-data['world_mm'],axis=1))>2e-5:
        raise ValueError('wrong scene')
    origin=np.mean(np.vstack([a,b]),axis=0)
    tree=bvh(allp-origin,np.vstack([t,i+len(p),j+len(p)+len(a)]))
    for yaw in yaws:
        c,s=np.cos(np.radians(yaw)),np.sin(np.radians(yaw))
        for k in (-1,1):
            direction=np.array([k*s,0,c])
            right=np.array([k*c,0,-s])
            def own(paths):
                return next(row for row in paths if k*p[row[len(row)//2],0]>0)
            lines=[own(data['charts'][:,0]),own(data['lower'][:,0]),own(np.split(data['contact'][0],2))]
            x=p[lines[0]]@right
            start=15+np.argmin(x[15:38])
            grid=np.linspace(x[start],x[64],401)[32:369]
            for name,line in zip(('upper','lower','contact'),lines):
                v=p[line]
                u=v@right
                pts=[]
                for h in grid:
                    ix=np.flatnonzero((u[:-1]<=h)&(u[1:]>h))
                    if not len(ix):
                        pts.append(None)
                        continue
                    w=((h-u[ix])/(u[ix+1]-u[ix]))[:,None]
                    cand=v[ix]*(1-w)+v[ix+1]*w
                    l=np.argmax(cand@direction)
                    point=cand[l]
                    hit,_,face,_=tree.ray_cast(point-origin+direction*80,-direction,81)
                    if hit is None: raise RuntimeError('missed surface')
                    pts.append([float(point[1]),float((np.asarray(hit)+origin-point)@direction),int(ix[l]),int(face)])
                yield dict(yaw=yaw,side=k,line=name,x=grid.tolist(),samples=pts)

if __name__=='__main__':
    src,dst,*angles=sys.argv[sys.argv.index('--')+1:]
    with np.load(src) as d,open(dst,'x') as f:
        for r in profile(d,list(map(float,angles))):
            f.write(json.dumps(r,allow_nan=False)+'\n')
            if r['yaw']==73:
                m=np.array([a[1] for a in r['samples'] if a])
                print(r['side'],r['line'],len(m),sum(m<.001),sum(m[:43]<.001),np.round(np.percentile(m,[0,50,100]),3))
