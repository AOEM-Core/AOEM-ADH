"""Matched camera-distance sweep. No geometry output or pose changes."""
import sys,json,csv
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from calibrate import load,inputs,matrix,visible,project

def camera(v,c,h):
    # Pinhole principal axis passes through the nominal cranial pivot.
    R=matrix(*c[3:])
    pivot=np.array([0.,0.,-100.])@R.T
    q=v@R.T-pivot
    d=1-h*q[...,2:3]
    assert d.min()>0
    # Z/(1-Z/D) interpolates affinely in screen-space triangles.
    return (q/d+pivot)*[c[2],-c[2],1]+[c[0],c[1],0]

def solve(v,uv,labels,start,h):
    _,ix,count=np.unique(labels,return_inverse=True,return_counts=True)
    weights=np.sqrt(len(ix)/count[ix]/len(count))
    span=np.array([60,60,.28*start[2],22,15,12])
    def err(t):return camera(v,t,h)[:,:2]-uv
    t=start.copy()
    for _ in range(5):
        w=weights/np.sqrt(np.maximum(1,np.linalg.norm(err(t),axis=1)/(3*start[2])))
        t=least_squares(lambda z:(err(z)*w[:,None]).ravel(),t,bounds=(start-span,start+span)).x
    return t

def main(app,base,sel,old,out):
    v,skin,ball,g,groups,ids=load(app,base,sel)
    xyz=v[ids]
    coeff=json.loads((old/'scale.json').read_text())['model_mm_per_u']
    split=json.loads((old/'cameras.json').read_text())
    charts=json.loads((app/'socket.json').read_text())['chart']
    rim=(ids>=0)&np.isin(ids,np.concatenate([ch[4][2] for ch in charts]))
    masks={'iris':groups=='globe','rim':rim,'brow':groups=='brows'}
    assert np.all(groups[rim]=='eyes')
    data={};camrows=[];records=[];trials=[]
    for key,start,uv,sig in inputs(app,base,old):
        np.testing.assert_allclose(camera(v,start,0),project(v,start),atol=1e-10)
        train=np.array(split[key]['train']);test=np.array(split[key]['test'])
        assert not set(train)&set(test) and not np.isin(groups[train],['eyes','brows','globe']).any()
        data[key]=(start,uv,sig,train,test)
    fitkeys=[k for k in data if k[:2] in ['02','07'] and k[-2:] in ['01','02','03']]
    assert len(fitkeys)==6
    for dist in (0,2000,1000,600,400):
        h=coeff/dist if dist else 0.
        cams={}
        for key,(start,uv,sig,train,test) in data.items():
            use=train.copy()
            for _ in range(10):
                c=solve(xyz[use],uv[use],groups[use],start,h)
                seen=visible(camera(v,c,h),skin,ids[use])
                if seen.all():break
                use=use[seen]
            assert seen.all()
            if not dist:np.testing.assert_allclose(c,split[key]['cameras']['free'],atol=.001)
            cams[key]=c
            e=np.linalg.norm(camera(xyz[test],c,h)[:,:2]-uv[test],axis=1)
            camrows.append([dist,key,len(use),len(test),*c,e.mean(),np.percentile(e,95)])
        for side,sign in [('L',1),('R',-1)]:
            def diff(k,reg,shift):
                idx=masks[reg]&(sign*xyz[:,0]>0)&(data[k][2]<4)
                assert idx.sum()>1
                return (camera(xyz[idx]+shift,cams[k],h)[:,:2]-data[k][1][idx]).mean(0)
            for kind,active in [('frozen',[]),('iris',['iris']),('pair',['iris','rim']),('half',['iris','rim']),('all',['iris','rim','brow'])]:
                def loss(t):
                    return np.concatenate([diff(k,r,t)/cams[k][2] for k in fitkeys for r in active])
                shift=least_squares(loss,np.zeros(3)).x if active else np.zeros(3)
                if kind=="half":shift*=.5
                for key in data:
                    if key in fitkeys or sign*data[key][0][3]>60:continue
                    residuals=[diff(key,r,shift if r in active else 0) for r in masks]
                    trials.append([dist,side,key,kind,*(shift*coeff),*np.ravel(residuals),*np.linalg.norm(residuals,axis=1),np.mean(np.linalg.norm(residuals,axis=1))])
            for region,mask in masks.items():
                idx=mask&(sign*xyz[:,0]>0)
                if region=='iris':assert idx.sum()==8
                def error(k,shift):
                    start,uv,sig,_,_=data[k]
                    ok=idx&(sig<4)
                    assert ok.sum()>1
                    return (camera(xyz[ok]+shift,cams[k],h)[:,:2]-uv[ok]).mean(0)
                def residual(t):
                    return np.concatenate([error(k,t)/cams[k][2] for k in fitkeys])
                delta=least_squares(residual,np.zeros(3)).x
                for key in data:
                    if key in fitkeys or sign*data[key][0][3]>60:continue
                    pre=error(key,0);post=error(key,delta)
                    records.append([dist,side,region,key,idx.sum(),*(delta*coeff),*pre,*post,np.linalg.norm(pre),np.linalg.norm(post)])
                print(dist,side,region,np.round(delta*coeff,2))
    for file,header,rows in [
        ('trials','mm side view kind dx dy dz ix iy rx ry bx by iris rim brow mean',trials),
        ('camera','mm view train_count test_count cx cy scale yaw pitch roll mae p95',camrows),
        ('transfer','mm side region view markers dx dy dz x0 y0 x1 y1 before after',records)]:
        with (out/(file+'.csv')).open('w',newline='') as f:
            w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
