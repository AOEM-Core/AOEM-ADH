"""Offline orthographic fitting of a trusted Studio rest mesh to annotated views."""
from pathlib import Path
import hashlib, json, sys
import numpy as np
from scipy.spatial.distance import cdist

def axes(camera):
    cx,cy,scale,yaw = camera
    c,s = np.cos(np.deg2rad(yaw)),np.sin(np.deg2rad(yaw))
    return np.array([[c,0,s],[0,-1,0]])*scale/90

def samples(p,edges,targets):
    i,j = edges.T
    lo,hi = np.minimum(p[i,1],p[j,1]),np.maximum(p[i,1],p[j,1])
    result=[]
    for y in np.unique(targets[:,0]):
        mask=(lo<=y)&(hi>y)
        a,b=i[mask],j[mask]
        if len(a)==0:
            raise ValueError(f'No mesh at scanline {y}')
        t=(y-p[a,1])/(p[b,1]-p[a,1])
        x=p[a,0]*(1-t)+p[b,0]*t
        for _,sign,target in targets[targets[:,0]==y]:
            k=np.argmax(x*sign)
            slope=(p[b[k],0]-p[a[k],0])/(p[b[k],1]-p[a[k],1])
            result.append((a[k],b[k],t[k],x[k]-target,np.clip(slope,-2,2)))
    return np.array(result).T

def fit(path,config,out):
    raw=path.read_bytes()
    n,m,k,l=map(int,np.frombuffer(raw,'<i4',4))
    quads=np.frombuffer(raw,'<i4',m*4,16).reshape(-1,4)
    faces=quads[:,[0,1,2,0,2,3]].reshape(-1,3)
    edges=np.unique(np.sort(np.stack((faces,np.roll(faces,1,1)),2).reshape(-1,2)),axis=0)
    base=np.frombuffer(raw,'<f4',offset=16+4*(m*4+l+n+12)).reshape(k+1,n,3)
    a=np.array(config['pose'],dtype=np.float32)
    if np.any(a[12:159]):
        raise ValueError('Use static shape channels only')
    v=(base[0]+np.einsum('i,ijk->jk',np.r_[a[:152],a[159:]],base[1:])).astype(float)
    # Symmetric residual field over the actual mesh. Use no holdout correspondences.
    coords=v.copy()
    coords[:,0]=abs(coords[:,0])
    centers=np.unique(np.round(coords/42),axis=0)*42
    B=np.exp(-cdist(coords,centers,'sqeuclidean')/(2*32**2))
    B/=B.sum(1,keepdims=True)
    bx=B*np.tanh(v[:,:1]/12)
    # Additional localized bases preserve eyelid, nasal, and lip landmarks.
    anchor=[]
    for view in config['views'].values():
        if view['hold']:continue
        for row in view.get('marks',[]):
            pos=np.array(row[3:6])@v[np.array(row[:3],int)]
            anchor.append(pos)
    if anchor:
        anchor=np.unique(np.round(np.array(anchor)/4)*4,axis=0)
        local=np.exp(-cdist(v,anchor,'sqeuclidean')/(2*10**2))
        local*=np.clip(1.4-local.sum(1,keepdims=True)*.1,.55,1)
        B=np.hstack((B,local*.33))
        bx=np.hstack((bx,local*.23))
    # Allow smooth horizontal asymmetry away from the symmetric skull field.
    coarse=np.unique(np.round(v/63),axis=0)*63
    side=np.exp(-cdist(v,coarse,'sqeuclidean')/(2*44**2))
    side/=side.sum(1,keepdims=True)
    B=np.hstack((B,side*.34))
    bx=np.hstack((bx,side*.62))
    width=B.shape[1]
    def design(weights,wx,d):
        return np.hstack((wx*d[:,0:1],weights*d[:,1:2],weights*d[:,2:3]))
    def geometry(c):
        return v+np.stack([mat@coef for mat,coef in zip((bx,B,B),c.reshape(3,-1))],1)
    def system(p,report=False):
        errors={};X=[];Y=[]
        for name,view in config['views'].items():
            if not report and view['hold']:continue
            camera=view['camera'];R=axes(camera)
            xy=p@R.T+camera[:2]
            if view.get('curve'):
                i,j,t,err,slope=samples(xy,edges,np.array(view['curve']))
                errors[name]=err
                if not report:
                    i=i.astype(int);j=j.astype(int)
                    interp=lambda b:b[i]*(1-t[:,None])+b[j]*t[:,None]
                    mat=design(interp(B),interp(bx),R[0]-slope[:,None]*R[1])
                    weight=np.sqrt(np.minimum(1,2/(abs(err)+1e-6)))*(1.8 if camera[3]==0 else 1.)
                    X.append(mat*weight[:,None]);Y.append(-err*weight)
            if view.get('marks'):
                pts=np.array(view['marks'])
                idx=pts[:,:3].astype(int);w=pts[:,3:6,None]
                average=lambda b:(b[idx]*w).sum(1)
                diff=average(xy)-pts[:,6:8]
                errors[name+'_marks']=np.linalg.norm(diff,axis=1)
                if not report:
                    factor=8 if camera[2]<70 else 3.5
                    for axis in range(2):
                        X.append(design(average(B),average(bx),R[axis:axis+1])*factor)
                        Y.append(-diff[:,axis]*factor)
        if report:
            return {k:[float(np.mean(abs(e))),float(np.percentile(abs(e),95)),float(max(abs(e)))] for k,e in errors.items()}
        return np.vstack(X),np.concatenate(Y)
    c=np.zeros(3*width)
    for step in range(6):
        X,Y=system(geometry(c))
        update=np.linalg.solve(X.T@X+np.eye(len(c))*2.5,X.T@Y-2.5*c)
        c=np.clip(c+.55*update,-8,8)
    result=geometry(c)
    out.mkdir(exist_ok=True)
    offsets=[[i,*d] for i,d in enumerate(result-v) if np.linalg.norm(d)>1e-6]
    asset=dict(Base=hashlib.sha256(raw).hexdigest(),Pose=a.tolist(),Keys={},Offsets=offsets)
    (out/'candidate.ya14').write_text(json.dumps(asset,separators=(',',':')))
    (out/'scores.json').write_text(json.dumps([system(p,True) for p in [v,result]],indent=2))
    np.savez(out/'fit.npz',before=v,after=result,faces=faces)
if __name__=='__main__':
    fit(Path(sys.argv[1]),json.loads(Path(sys.argv[2]).read_text()),Path(sys.argv[3]))
