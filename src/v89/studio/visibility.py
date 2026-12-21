"""Orthographic self-occlusion of the nasal rim on a static quad surface."""
import numpy as np
import sys,json

def inspect(d,params,targets,roll):
    p=d['world_mm']
    q=np.roll(d['q'],roll,axis=1)
    tri=p[q[:,[[0,1,2],[0,2,3]]].reshape(-1,3)]
    result=[]
    for g,target in zip(sorted(d['charts'],key=lambda g:p[g[0,0],0]),targets):
        points=p[g[0,:23]]
        t=tri[(tri[:,:,:2].max(1)>=points[:,:2].min(0)).all(1)&
              (tri[:,:,:2].min(1)<=points[:,:2].max(0)).all(1)]
        a,b,c=t.transpose(1,0,2)
        u,v=b-a,c-a
        def cross(x,y):
            return x[:,0]*y[:,1]-x[:,1]*y[:,0]
        det=cross(u,v)
        delta=[]
        for x in points:
            with np.errstate(divide='ignore',invalid='ignore'):
                s,h=cross(x-a,v)/det,cross(u,x-a)/det
                front=(a+s[:,None]*u+h[:,None]*v)[:,2]
            hits=front[(s>=-1e-8)&(h>=-1e-8)&(s+h<=1+1e-8)]
            delta.append(float(hits.max()-x[2]))
        i=next(i for i,h in enumerate(delta) if h<1e-5)
        result.append(dict(first=i,offset_px=float(points[i,0]*params['px_per_mm']+params['origin_px'][0]-target),depth_mm=delta))
    return result

if __name__=='__main__':
    params=json.load(open(sys.argv[1]))
    for path in sys.argv[2:]:
        with np.load(path,allow_pickle=False) as d:
            print(json.dumps([inspect(d,params,params['target_px'],k) for k in (0,1)],allow_nan=False))
