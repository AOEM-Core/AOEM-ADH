"""Refine a selected surface against fixed orthographic scanlines. No camera updates."""
import json
from pathlib import Path
import sys
import numpy as np
from scipy.spatial.distance import cdist
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v24/studio'))
from fit import axes

def scan(p,edges,rows):
    a,b=edges.T
    y=p[:,1]
    lo=np.minimum(y[a],y[b])
    hi=np.maximum(y[a],y[b])
    order=rows[:,0]
    left=np.searchsorted(order,lo)
    right=np.searchsorted(order,hi)
    count=right-left
    edge=np.repeat(np.arange(len(count)),count)
    line=np.arange(len(edge))+np.repeat(left-np.cumsum(count)+count,count)
    i,j=a[edge],b[edge]
    w=(order[line]-y[i])/(y[j]-y[i])
    x=p[i,0]*(1-w)+p[j,0]*w
    s=x*rows[line,1]
    best=np.full(len(rows),-np.inf)
    np.maximum.at(best,line,s)
    if not np.isfinite(best).all():
        raise ValueError('Missing contour row')
    winner=np.flatnonzero(best[line]==s)
    active=np.zeros(len(rows),int)
    active[line[winner]]=winner
    i,j=i[active],j[active]
    slope=(p[j,0]-p[i,0])/(y[j]-y[i])
    return i,j,w[active],x[active]-rows[:,2],slope

def solve(src,config,mask,output):
    fit=np.load(src/'fit.npz')
    v=fit['after']
    faces=fit['faces']
    edges=np.unique(np.sort(np.stack((faces,np.roll(faces,1,1)),2).reshape(-1,2)),axis=0)
    views=json.loads(config.read_text())['views']
    targets=[]
    for name,view in views.items():
        if view['hold'] or not view.get('curve'):continue
        camera=view['camera']
        targets.append((name,axes(camera),camera[:2],np.array(view['curve'])))
    region=np.load(mask)
    assert region.dtype==bool and region.shape==(len(v),)
    # Compact bases decay to zero outside the selection.
    ids=np.flatnonzero(region)
    _,pick=np.unique(np.round(v[ids]/14),axis=0,return_index=True)
    centers=v[ids[pick]]
    basis=np.zeros((len(v),len(centers)))
    dist=cdist(v[ids],centers,'sqeuclidean')
    weights=np.exp(-dist/(2*12**2))
    weights/=weights.sum(1,keepdims=True)
    boundary=np.unique(edges[np.logical_xor(region[edges[:,0]],region[edges[:,1]])])
    rim=boundary[~region[boundary]]
    falloff=np.minimum(1,cdist(v[ids],v[rim]).min(1)/10) if len(rim) else np.ones(len(ids))
    basis[ids]=weights*(falloff**2*(3-2*falloff))[:,None]
    # Cull static edges that never win the projection for any scanline.
    variable=region[edges].any(1)
    fixed=edges[~variable]
    selected=edges[variable]
    active={}
    for name,R,offset,rows in targets:
        a,b,*_=scan(v@R.T+offset,fixed,rows)
        active[name]=np.vstack((selected,np.unique(np.column_stack((a,b)),axis=0)))
    def mesh(x):
        m=v.copy()
        m[ids]+=basis[ids]@x.reshape(3,-1).T
        return m
    def measure(x,deriv=True):
        m=mesh(x)
        scores={};jac=[];rhs=[];loss=0
        for name,R,offset,rows in targets:
            a,b,t,e,s=scan(m@R.T+offset,active[name],rows)
            scores[name]=[float(np.mean(abs(e))),float(np.percentile(abs(e),95)),float(max(abs(e)))]
            wt=2.3 if abs(R[0,2])<1e-6 and R[0,0]>0 else 1.
            loss+=wt*float(e@e+.008*(e**4).sum())
            if not deriv:continue
            keep=region[a]|region[b]
            j,k,u=a[keep],b[keep],t[keep,None]
            phi=(1-u)*basis[j]+u*basis[k]
            direction=R[0]-np.clip(s[keep,None],-12,12)*R[1]
            A=np.hstack([phi*direction[:,i:i+1] for i in range(3)])
            scale=np.sqrt(wt*(1+.016*e[keep]**2))
            jac.append(A*scale[:,None]);rhs.append(-e[keep]*scale)
        loss+=.45*x@x
        if deriv:return loss,scores,np.vstack(jac),np.concatenate(rhs)
        return loss,scores
    x=np.zeros(3*basis.shape[1])
    start=measure(x,False)[1]
    front=[k for k,R,_,_ in targets if abs(R[0,2])<1e-6 and R[0,0]>0]
    for _ in range(20):
        loss,scores,A,b=measure(x)
        dx=np.linalg.solve(A.T@A+np.eye(len(x))*.65,A.T@b-.45*x)
        proposals=[dx]
        for sign in (-1,1):
            for upper in (True,False):
                section=(centers[:,0]*sign>0)&((centers[:,1]>-30)==upper)
                proposals.append(dx*np.tile(section,3))
        accepted=False
        for change in proposals:
          for step in [.85,.4,.18,.07,.025,.01]:
            q=np.clip(x+step*change,-6,6)
            cost,trial=measure(q,False)
            if any(trial[k][2]>start[k][2]+1e-5 or trial[k][0]>start[k][0]+.03 for k in front):continue
            if any(trial[k][0]>start[k][0]+.035 or trial[k][2]>start[k][2]+.35 for k in trial):continue
            if cost<loss-1e-4:
                x=q;loss=cost;accepted=True
                break
        if not accepted:break
    # Small, localized line searches for extrema that change their active triangle.
    def merit(q):
        loss,scores=measure(q,False)
        for k,stats in scores.items():
            avg,p95,peak=stats
            loss+=4200*max(0,avg-start[k][0])+300*max(0,p95-start[k][1])
            loss+=500*max(0,peak-start[k][2])+2*peak**2
        return loss
    cost=merit(x)
    for width,amount in [(14.,1.2),(9.,.45),(8.,.18)]:
        focus=[]
        for name,R,offset,rows in targets:
            a,b,t,e,s=scan(mesh(x)@R.T+offset,active[name],rows)
            for i in np.argsort(-abs(e))[:30]:
                if abs(e[i])<2:break
                j=a[i] if region[a[i]] else b[i]
                if region[j] and all(np.linalg.norm(v[j]-v[k])>14 for k in focus):
                    focus.append(j)
        for j in focus:
            field=np.exp(-np.sum((centers-v[j])**2,1)/(2*width**2))
            for axis in (1,0,2):
                change=(np.eye(3)[axis,:,None]*field).ravel()
                for sign in (1,-1):
                    q=np.clip(x+sign*amount*change,-6,6)
                    trial=merit(q)
                    if trial<cost:
                        x=q;cost=trial
                        break
    m=mesh(x)
    assert np.array_equal(v[~region],m[~region])
    print('Selected',len(ids),'peak displacement',np.linalg.norm(m-v,axis=1).max())
    final=measure(x,False)[1]
    for k in start:print(k,np.round([start[k],final[k]],3).tolist())
    output.mkdir(exist_ok=False)
    asset=json.loads((src/'candidate.ya14').read_text())
    asset['Offsets']=[[i,*d] for i,d in enumerate(m-fit['before']) if np.linalg.norm(d)>1e-6]
    (output/'candidate.ya14').write_text(json.dumps(asset,separators=(',',':')))
    (output/'scores.json').write_text(json.dumps([start,final],indent=2))
    np.savez(output/'fit.npz',before=fit['before'],after=m,faces=faces)

if __name__=='__main__':
    solve(*map(Path,sys.argv[1:]))
