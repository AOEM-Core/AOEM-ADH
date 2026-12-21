"""Report projected chain directions. Use fixed vertex ranges in every mesh.
The profile drawing guides are fit observations, not independent test data.
"""
import sys
from pathlib import Path
import json
import numpy as np
from arc import read_guides


def measure(data,angle,targets):
    p=data['world_mm']
    def project(a):
        return np.abs(a[...,0])*np.cos(angle)-a[...,2]*np.sin(angle)
    result={}
    for mesh in data['charts']:
        sign=np.sign(p[mesh[0,36],0])
        c=next(x for x in np.split(data['contact'][0],2) if sign*p[x[0],0]>0)
        names=('rim','support1','support2','contact')
        ids=(mesh[0],mesh[4],mesh[8],c)
        paths={}
        origin=np.min(project(p[mesh[0,15:38]]))
        span=project(p[mesh[0,64]])-origin
        if not span>0:
            raise ValueError('Not a profile')
        for m,chain in enumerate(ids):
            pts=p[chain]
            u=project(pts)
            y=pts[:,1]
            t=(u-origin)/span
            # Each numbered bin is an actual chord, not a fitted tangent.
            def chord(start,stop):
                return float(np.degrees(np.arctan2(y[stop]-y[start],u[stop]-u[start])))
            intervals=[(36,42),(42,48),(48,56),(56,64),(64,len(chain)-1)]
            if m==3:
                intervals=[(38,44),(44,50),(50,58),(58,66),(66,len(chain)-1)]
            output={'chords_deg':{f'{i}-{j}':chord(i,j) for i,j in intervals}}
            if m<3:
                a=np.arange(36,64,2)
                b=a+2
                positions=(t[a]+t[b])/2
                measured=np.arctan2(y[b]-y[a],u[b]-u[a])
                expected=np.arctan(targets[m].derivative()(positions.clip(0,1 if not m else .91)))
                error=np.degrees(measured-expected)
                output.update(mean_abs_deg=float(np.mean(abs(error))),max_abs_deg=float(max(abs(error))),
                              segment_deg=np.degrees(measured).tolist(),target_deg=np.degrees(expected).tolist(),
                              normalized_u=positions.tolist())
            paths[names[m]]=output
        result[str(int(sign))]=paths
    result['mean_abs_deg']=float(np.mean([result[sign][k]['mean_abs_deg']
                              for sign in ('1','-1') for k in names[:3]]))
    return result


if __name__=='__main__':
    image,config,output=map(Path,sys.argv[1:4])
    yaw,curves=read_guides(image,config)
    report={'yaw_deg':float(np.degrees(yaw)),
            'note':'Angles positive upwards towards temple. Surface rows 0/4/8, columns 36..64 every two. Contact is a separate internal path. Both sides mirrored to face left. Camera assumed and curves used in fitting.',
            'trials':{}}
    for arg in sys.argv[4:]:
        label,path=arg.split('=',1)
        with np.load(path,allow_pickle=False) as d:
            results=measure(d,yaw,curves)
        report['trials'][label]=results
        print(label,'MAE',round(results['mean_abs_deg'],3))
        for name,info in results['1'].items():
            print(name,*np.round(list(info['chords_deg'].values()),2))
    with output.open('x',encoding='utf-8') as f:
        json.dump(report,f,indent=2,allow_nan=False)
