"""Estimate small rigid globe translations from reviewed iris centers.
The profile measurements constrain the front envelope, not pupil depth.
"""
from pathlib import Path
import json,sys,numpy as np
from scipy.optimize import least_squares

def solve(old,out,mapping,groups,measure,scale):
    fit=np.load(old/'fit.npz')
    v=fit['after'].astype(float)
    model=np.load(groups)
    g=dict(zip(model['vertex_group_names'],model['vertex_groups'][:,np.load(mapping)]>.5))
    views=json.loads((old/'views.json').read_text())['views']
    delta=np.zeros_like(v)
    for eye,obs in json.loads(measure.read_text(encoding='utf-8-sig')).items():
        a=g[eye+'_eye']
        center=v[a&g['pupils']].mean(0)
        A=[];b=[];w=[]
        for key,(tx,ty) in obs.items():
            x,y,s,yaw=views[key]['camera']
            c,d=np.cos(np.deg2rad(yaw)),np.sin(np.deg2rad(yaw))
            P=np.array([[c,0,d],[0,-1,0]])*s/90
            if ty is None:
                tip=v[a,2].max()
                A.append(P[0]);b.append(tx-x-d*tip*s/90);w.append(.45)
            else:
                A.extend(P)
                b.extend([tx-x,ty-y]-P@center)
                w.extend([1,1] if yaw==0 else [.65,.65])
        A,b,w=map(np.asarray,(A,b,w))
        def residual(t):return np.r_[w*(A@t-b),t*[.9,.9,1.2]]
        shift=least_squares(residual,[0,0,0],loss='soft_l1').x*scale
        delta[a]=shift
        print(eye,'shift',shift.round(4),'before',b.round(2),'after',(b-A@shift).round(2))
    if out.resolve()==old.resolve() or not 0<=scale<=1:raise ValueError()
    doc=json.loads((old/'Characters/candidate.ya14').read_text())
    assert [row[0] for row in doc['Offsets']]==list(range(len(v)))
    for row,d in zip(doc['Offsets'],delta):
        row[1:]=(np.array(row[1:])+d).tolist()
    np.savez(out/'fit.npz',before=fit['before'],after=v+delta,source=v,faces=fit['faces'])
    (out/'Characters/candidate.ya14').write_text(json.dumps(doc))
if __name__=='__main__':solve(*map(Path,sys.argv[1:6]),float(sys.argv[6]))
