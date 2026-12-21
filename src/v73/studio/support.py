"""Fair the lower-lid transition over a fixed globe, upper lid and seam."""
import argparse
from pathlib import Path
import numpy as np
from scipy.interpolate import PchipInterpolator
from scipy.ndimage import gaussian_filter


def ramp(x):
    s=np.clip(x,0.,1.)
    return s**3*(10+s*(6*s-15))


def wall(q,grid,contacts):
    # Walk the actual quads from the lower outer lip to the meeting edge.
    # Index the unique opposite half-edge, not the closest point in space.
    rows=[grid[1],grid[0]]
    for step in range(4):
        prev,last=rows[-2:]
        inside=last[10+step:63-step]
        hit=q[np.isin(q,inside).any(axis=1)]
        adj={v:set() for v in inside}
        for a,b in zip(hit.ravel(),np.roll(hit,1,axis=1).ravel()):
            if a in adj:adj[a].add(b)
            if b in adj:adj[b].add(a)
        result=np.full_like(last,-1)
        for j in range(10+step,63-step):
            opposite=adj[last[j]]-{prev[j],last[j-1],last[j+1]}
            if len(opposite)!=1:
                raise ValueError('Unexpected pole at margin')
            result[j]=opposite.pop()
        rows.append(result)
    rows=np.array(rows[1:])[:,14:59]
    if not np.isin(rows[-1],contacts).all():
        raise ValueError('Contact boundary not found')
    return rows


def fit_eye(data,grid,upper,eye,args):
    p=data['world_mm']
    rear=eye[eye[:,2]<np.median(eye[:,2])]
    c=np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],
                      (rear**2).sum(1),rcond=None)[0][:3]
    r=np.linalg.norm(rear-c,axis=1).mean()
    sign=np.sign(c[0])
    from scipy.interpolate import CubicHermiteSpline, RectBivariateSpline
    from scipy.ndimage import gaussian_filter1d
    from section import intersect
    skin=p[grid]-c
    # Sample outer face on meridians from the actual rim to mid cheek.
    # In the local frame +x always points toward the temple.
    local=(p-c)*[sign,1,1]
    xx=np.linspace(-1.29*r,1.88*r,113)
    distance=np.linspace(0.,2.30*r,94)
    lip=local[grid[0,10:66]]
    lip_curve=PchipInterpolator(lip[:,0],lip[:,1:])
    def at(x):
        return lip_curve(np.clip(x,lip[0,0],lip[-1,0]))
    y0=at(xx)[:,0]
    tris=data['q'][:,[0,1,2,0,2,3]].reshape(-1,3)
    # Crop only triangles that cannot touch any requested plane or height.
    a=local[tris]
    tris=tris[(a[:,:,0].min(1)<xx[-1])&(a[:,:,0].max(1)>xx[0])&
              (a[:,:,1].min(1)<y0.max())&(a[:,:,1].max(1)>y0.min()-distance[-1])]
    depth=[]
    for x,y in zip(xx,y0):
        lines=intersect(local,tris,x)[0]
        a,b=lines.transpose(1,0,2)
        h=y-distance[:,None]
        t=(h-a[:,0])/np.where(a[:,0]!=b[:,0],b[:,0]-a[:,0],1)
        z=np.where((a[:,0]>h)!=(b[:,0]>h),a[:,1]+t*(b[:,1]-a[:,1]),-np.inf)
        depth.append(z.max(1))
    depth=np.array(depth)
    if not np.isfinite(depth).all():
        raise ValueError('Incomplete skin section')
    # Use the median central upper-lid radius from this eye to set the
    # lower rim support, and measure the lag on each meridian separately.
    upper_pts=local[upper[:9,24:49]]
    shell=np.median(np.linalg.norm(upper_pts,axis=2))
    desired=np.sqrt(np.maximum(0.,shell**2-xx**2-y0**2))
    shoulder=ramp((xx/r+.84)/.54)*ramp((1.01-xx/r)/.42)
    lead=np.clip(desired-depth[:,0],0.,r*.055)*shoulder*args.advance
    lead=gaussian_filter1d(lead,4.2)
    base=depth[:,0]+lead
    # The lower rim takes the sphere's receding tangent. Ease into
    # the measured cheek slope without a second inward step.
    end=distance[-1]
    tail=depth[:,-1]
    end_slope=(tail-depth[:,-8])/(distance[-1]-distance[-8])
    apex=.58*r
    slope=y0/np.maximum(desired,.7*r)
    mid=base+args.hollow*apex*slope*.33+.072*(tail-base)
    goal=CubicHermiteSpline([0.,apex,end],np.stack([base,mid,tail]),
          np.stack([slope*args.recession,np.full_like(base,.018),end_slope]))(distance).T
    raw=np.maximum(goal-depth,0.)
    # A wider transition across meridians limits the central prominence.
    # Match the measured surface at the distal boundary and keep the nose.
    width=xx[1]-xx[0]
    broad=gaussian_filter(raw,(args.blur/width,3.6),mode='nearest')
    near=gaussian_filter(raw,(1.35/width,.8),mode='nearest')
    near[:,0]=lead
    blend=ramp((distance-.18*r)/(.52*r))[None,:]
    dz=near*(1-blend)+blend*broad
    dz*=ramp((xx[:,None]/r+1.28)/.62)*ramp((1.86-xx[:,None]/r)/.62)
    dz*=ramp((end-distance)/(.62*r))[None,:]*args.gain
    field=RectBivariateSpline(xx,distance,dz)
    # Only affect the outer skin. The known chart supplies the first
    # few rows and all deeper points must lie on the frontal envelope.
    x,y,z=local.T
    d=at(x)[:,0]-y
    mask=(x>xx[0])&(x<xx[-1])&(d>1.)&(d<end)&(z>-8.)
    mask[data['counts'][0]:]=False
    i=np.flatnonzero(mask)
    outer=RectBivariateSpline(xx,distance,depth).ev(x[i],d[i])
    i=i[np.abs(outer-z[i])<.55]
    update=np.zeros(len(p))
    update[i]=field.ev(x[i],d[i])
    i=grid[:14].ravel()
    update[i]=field.ev(x[i],np.maximum(0.,d[i]))
    # Taper away from both canthi before reaching the wall chart boundary.
    v,u=np.indices(grid.shape)
    keep=ramp((u-14)/9)*ramp((58-u)/9)
    w=ramp((v-1)/11)
    update[grid]*=keep*(1-w)+w
    # Restrict the curved relief to the cap actually occupied by the
    # projected globe. The broad cheek continuation is held below it.
    if args.cap:
        from scipy.spatial import ConvexHull
        ball=(eye-c)*[sign,1,1]
        ring=ball[ConvexHull(ball[:,:2]).vertices,:2]
        bottom=ring[ring[:,1]<0]
        bottom=bottom[np.argsort(bottom[:,0])]
        X=x[grid]
        Y=y[grid]
        foot=np.interp(X,bottom[:,0],bottom[:,1],left=0.,right=0.)
        rise=at(X)[:,:,0]-foot
        t=np.clip((at(X)[:,:,0]-Y)/np.maximum(.001,rise),0.,1.)
        # Scale the central relief by the sagitta of the measured chord.
        radius=np.sqrt(np.maximum((.6*r)**2,shell**2-X**2))
        sag=radius-np.sqrt(np.maximum(0.,radius**2-(.5*rise)**2))
        cap=args.cap*sag*(16*(t*(1-t))**2)*ramp(rise/(.34*r))*keep
        cap[0]=0.
        if np.any(cap[-1]) or np.any(cap[Y<=foot]):
            raise ValueError('Cap reaches beyond globe')
        update[grid]+=cap
        print('relief',cap.max(),'max vertical cap span',rise.max())
    margin=wall(data['q'],grid,data['contact'][1])
    values=update[margin[0]]
    update[margin]=np.array([1.,.88,.54,.18,0.])[:,None]*values[None,:]
    update[update<1.e-6]=0.
    if np.any(update[upper]) or np.any(update[data['contact']]):
        raise ValueError('Protected upper lid or contact changed')
    print('eye',int(sign),'radius',r,'upper shell',shell,'rim advance',values.max(),
          'peak',update.max(),'at',local[np.argmax(update)],'affected',np.count_nonzero(update))
    return update


def run(args):
    with np.load(args.source,allow_pickle=False) as f:
        data=dict(f)
    p=data['world_mm']
    n,n0,n1=data['counts']
    eyes=(p[n:n+n0],p[n+n0:])
    total=np.zeros(len(p))
    for grid,upper in zip(data['lower'],data['charts']):
        eye=next(a for a in eyes if a[0,0]*p[grid[0,36],0]>0)
        change=fit_eye(data,grid,upper,eye,args)
        if np.any((change!=0)&(total!=0)):
            raise ValueError('Overlapping patches')
        total+=change
    if (not np.isfinite(total).all() or np.any(total[n:]) or np.any(total[data['charts']])
        or np.any(total[data['contact']]) or not np.any(total)):
        raise ValueError('Invalid patch')
    data['world_mm'][:,2]+=total
    data['fit'][:,2]+=total/data['mm']
    with args.dest.open('xb') as f:
        np.savez(f,**data)


if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('source',type=Path)
    cli.add_argument('dest',type=Path)
    cli.add_argument('--advance',type=float,default=.86)
    cli.add_argument('--recession',type=float,default=.62)
    cli.add_argument('--hollow',type=float,default=1.0)
    cli.add_argument('--blur',type=float,default=3.15)
    cli.add_argument('--gain',type=float,default=1.)
    cli.add_argument('--cap',type=float,default=0.)
    run(cli.parse_args())
