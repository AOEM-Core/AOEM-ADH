"""Reflow the lateral jaw or the temporal cage on its original surface in profile.

--ref takes the side pair marked on the left, reference on the right.
When omitted, an analytic jaw tangent field is used and scores are relative
to that field only. No image is embedded in, or exported by, the solver.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, binary_dilation, label
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import ConvexHull,cKDTree
from scipy.sparse import coo_matrix, hstack, vstack, diags, block_diag
from scipy.sparse.linalg import spsolve

from fan import wrap, norm, distance, trace_surface, directions


def guide(x,y):
    return (.0041*(x-49.)+.0016*(y+65.),-1.2-.016*(y+65.)-.004*(x-50.))


def field(path,source_frame,target_frame,temple=False):
    if temple and path is None:
        raise ValueError('The temple solve needs the marked side view')
    if path is None:
        hull = ConvexHull([[28,-75],[39,-63],[62,-55],[73,-57],[70,-67],[52,-77],[32,-79]])
        return lambda m: np.column_stack(guide(*m.T)),hull.equations
    image = np.asarray(Image.open(path).convert('RGB'),float)
    if image.shape != (842,1926,3):
        raise ValueError('Expected full calibrated side pair')
    top, bottom = (320,540) if temple else (600,len(image))
    r,g,b = image[top:bottom,:777].transpose(2,0,1)
    red = (r-g>58)&(r-b>35)&(r<200)&(g<40)
    cc,n = label(binary_dilation(red,iterations=2))
    if not n:
        raise ValueError('No lower jaw mark')
    cy,cx = np.where(cc==1+np.argmax(np.bincount(cc.ravel())[1:]))
    ox,oy,s = source_frame
    hull = ConvexHull(np.c_[(cx-ox)/s,(oy-top-cy)/s])
    y0, y1 = (218,557) if temple else (540,len(image))
    crop = image[y0:y1,1220:1610]
    gray = crop.mean(2)
    xx,yy,xy = [gaussian_filter(gray,2.1,order=o) for o in [(0,2),(2,0),(1,1)]]
    theta = wrap(.5*np.arctan2(-2*xy,xx-yy)+np.pi/2)
    strength = np.hypot(xx-yy,2*xy)
    ok = (strength>.22)&(xx+yy>strength*.72)
    if temple:
        ok &= gaussian_filter(np.ptp(crop,2),1.8)<24.
    cy,cx = np.where(ok)
    ox,oy,s = target_frame
    pts = np.c_[(cx+1220-ox)/s,(oy-y0-cy)/s]
    tree = cKDTree(pts)
    a,w = theta[ok],strength[ok]
    X,Y = np.arange(18.,83.,2.),np.arange(-82.,-36.,2.)
    if temple:
        X,Y = np.arange(24.,81.,2.),np.arange(-31.,27.,2.)
    angles = np.zeros((len(X),len(Y),2))
    for i,x in enumerate(X):
        for j,y in enumerate(Y):
            idx = tree.query_ball_point([x,y],7.9)
            local = a[idx]
            weight = np.minimum(w[idx],2.)*np.exp(-.5*(((pts[idx]-[x,y])/3.25)**2).sum(1))
            initial = (.08,1.52) if temple else guide(x,y)
            for family,start in enumerate(initial):
                t = start
                for sigma in (.34,.26,.21,.18):
                    d = wrap(local-t)
                    g = weight*np.exp(-.5*(d/sigma)**2)
                    t += float(d@g)/(g.sum()+1)
                    t = np.clip(t,start-.46,start+.46)
                angles[i,j,family] = t
            # At the neck turn, the two projected families may briefly coincide.
            if abs(angles[i,j,0]-angles[i,j,1]) < np.radians(22):
                angles[i,j,0] = .5*(initial[0]+angles[i,j,0])
    return RegularGridInterpolator((X,Y),gaussian_filter(angles,(.8,.8,0)),bounds_error=False,
                                   fill_value=None),hull.equations


def adjust(data,side,field,hull,strength,temple=False,args_weight=4.):
    # Same screen axes for both cheeks, depth towards the visible cheek.
    p = data['world_mm'][:,[2,1,0]]*[1.,1.,side]
    q = data['q'][:,[0,3,2,1]] if side>0 else data['q']
    xy = p[:,:2]
    x,y = xy.T
    z = p[:,2]
    # Apply a C1 falloff outside the marked area and near stable regions.
    mask = (x>18)&(x<81)&(z>12)&(y<-42)&(y>-79)
    if temple:
        mask = (x>28)&(x<72)&(z>39)&(y>-28)&(y<19)
        for table in (data['charts'][:,:9], data['lower'][:,:3], data['contact']):
            mask[table] = False
    mask[data['extra']] = False
    idx = np.flatnonzero(mask)
    inside = distance(xy[idx],hull)
    mask[idx[inside>=11.9]] = False
    co = q[mask[q].any(1)]
    near = np.unique(co)
    sample = trace_surface(p,co[:,[0,1,2,0,2,3]].reshape(-1,3))
    front = np.zeros(len(p),bool)
    front[near] = abs(sample(p[near])-z[near])<1.e-5
    mask &= front
    tri = co[:,[0,1,2,0,2,3]].reshape(-1,3)
    ta,tb,tc = p[tri].transpose(1,0,2)
    tn = np.cross(tb-ta,tc-ta)
    mask[tri[tn[:,2]<.17*norm(tn)]] = False
    mask[co[(~front[co]).any(1)]] = False
    edges = np.unique(np.sort(np.c_[co.ravel(),np.roll(co,1,axis=1).ravel()],axis=1),axis=0)
    # Freeze one ring next to any occlusion or boundary of the visible skin.
    mask[edges[~front[edges].all(1)]] = False
    edges = edges[mask[edges].any(1)]
    nodes = np.flatnonzero(mask)
    a,b = edges.T
    D = coo_matrix((np.tile([-1.,1.],len(a)), (np.repeat(np.arange(len(a)),2),edges.ravel())),
                   shape=(len(a),len(p))).tocsr()
    free = D[:,nodes]
    # Solve in projected XY, using the original depth field for the update.
    ref = data['anchor'][:,[2,1]]
    T,_,family = directions(ref[a],ref[b],field)
    err = wrap(T-np.arctan2(y[b]-y[a],x[b]-x[a]))
    lengths = norm(xy[b]-xy[a]).clip(.12)
    mid = (xy[b]+xy[a])*.5
    def smooth(t):
        t = np.clip(t,0,1)
        return t*t*(3-2*t)
    taper = smooth((10.6-distance(mid,hull))/10.8)
    if temple:
        taper *= smooth((mid[:,1]+23)/14)*smooth((14-mid[:,1])/13)
        taper *= smooth((mid[:,0]-31)/13)*smooth((68-mid[:,0])/9)
    else:
        taper *= smooth((mid[:,1]+79)/6)*smooth((-mid[:,1]-42)/8)
        taper *= smooth((mid[:,0]-18)/8)*smooth((81-mid[:,0])/8)
    wt = np.where(family==0,0.4,0.45 if temple else 1.)*strength*taper*np.sqrt(1.+(err/.77)**2)
    J = diags(wt/lengths)@hstack([diags(-np.sin(T))@free,diags(np.cos(T))@free])
    rhs = wt*np.sin(err)
    # Regularize complete control chords alongside their four segments.
    cage = data['cage'].reshape(-1,4,2)
    i,j = cage[:,0,0],cage[:,-1,1]
    keep = mask[i]&mask[j]
    i,j = i[keep],j[keep]
    phi,_,group = directions(ref[i],ref[j],field)
    dv = xy[j]-xy[i]
    length = norm(dv).clip(.25)
    residual = wrap(phi-np.arctan2(dv[:,1],dv[:,0]))
    w = strength*args_weight*smooth((7-distance((xy[i]+xy[j])*.5,hull))/8)
    w *= np.where(group==0,1.18,1.)
    M = coo_matrix((np.tile([-1.,1.],len(i)), (np.repeat(np.arange(len(i)),2),
                    np.c_[i,j].ravel())),shape=(len(i),len(p))).tocsr()[:,nodes]
    J = vstack([J,hstack([diags(-w*np.sin(phi)/length)@M,diags(w*np.cos(phi)/length)@M])])
    rhs = np.r_[rhs,w*np.sin(residual)]
    # Chain the frontal projection through the local skin tangent plane.
    nr = np.zeros_like(p)
    np.add.at(nr,tri.ravel(),tn.repeat(3,axis=0))
    grad = -nr[nodes,:2]/np.maximum(nr[nodes,2:3],1.e-10)
    front,regions = data['front_field']
    initial = data['anchor'][:, :2]*[side,1.]
    phi,_,_ = directions(initial[i],initial[j],front)
    f = p[:,[2,1]]
    dv = f[j]-f[i]
    residual = wrap(phi-np.arctan2(dv[:,1],dv[:,0]))
    weight = smooth((5-distance((initial[i]+initial[j])*.5,regions[side,'cheek']))/6)
    weight *= data['front_gain']*strength
    scale = weight/norm(dv).clip(.6)
    A = diags(-scale*np.sin(phi))@M
    J = vstack([J,hstack([A@diags(grad[:,0]),A@diags(grad[:,1])+diags(scale*np.cos(phi))@M])])
    rhs = np.r_[rhs,weight*np.sin(residual)]
    # Preserve spacing and keep displacement smooth across fine grid lines.
    L = (D.T@free)[np.unique(edges)]
    regular = vstack([.47*diags(1./lengths)@free, 4.35*L, .025*diags(np.ones(len(nodes)))])
    R = block_diag([regular,regular])
    # Penalize changes of projected area as well as changes in edge length.
    face = tri[mask[tri].any(axis=1)]
    a0,b0,c0 = xy[face].transpose(1,0,2)
    ab,ac = b0-a0,c0-a0
    area = ab[:,0]*ac[:,1]-ab[:,1]*ac[:,0]
    delta = np.roll(xy[face],-1,axis=1)-np.roll(xy[face],1,axis=1)
    def area_jac(d):
        num = (d/area[:,None]).ravel()
        return coo_matrix((num,(np.repeat(np.arange(len(face)),3),face.ravel())),
                          shape=(len(face),len(p))).tocsr()[:,nodes]
    R = vstack([R,1.05*hstack([area_jac(delta[:,:,1]),-area_jac(delta[:,:,0])])])
    cx,cy = np.cos(T-err),np.sin(T-err)
    L = diags(1/lengths)@free
    R = vstack([R,.64*hstack([diags(cx)@L,diags(cy)@L])])
    u = spsolve((J.T@J+R.T@R).tocsc(),J.T@rhs)
    dx = u.reshape(2,-1).T
    nr = np.zeros_like(p)
    np.add.at(nr,tri.ravel(),tn.repeat(3,axis=0))
    nh = nr[nodes]
    dz = -(dx*nh[:,:2]).sum(axis=1)/np.maximum(nh[:,2],1e-10)
    rr = norm(np.c_[dx,dz])*np.maximum(1.,19./z[nodes])
    dx *= (1+(rr/(3.2 if temple else 6.3))**4)[:,None]**(-.25)
    base = p[co[:,[0,1,2,0,2,3,1,2,3,1,3,0]].reshape(-1,3)]
    def normals(a):
        return np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0])
    N = normals(base)
    N2 = np.sum(N*N,axis=1)
    for t in .83**np.arange(28):
        candidate = p.copy()
        candidate[nodes,:2] += t*dx
        candidate[nodes,2] = sample(candidate[nodes])
        invalid = (np.abs(candidate[nodes,2]-z[nodes])>5*norm(dx)*t+.0001)
        candidate[nodes[invalid]] = p[nodes[invalid]]
        if norm(candidate[nodes]-p[nodes]).max()>7.7:
            continue
        B = candidate[co[:,[0,1,2,0,2,3,1,2,3,1,3,0]].reshape(-1,3)]
        M = normals(B)
        factor = (M*N).sum(1)/N2
        lengths3 = norm(candidate[a]-candidate[b])/norm(p[a]-p[b])
        if factor.min()>.53 and factor.max()<1.82 and lengths3.min()>.58 and lengths3.max()<1.62:
            break
    else:
        raise ValueError('No safe update')
    cage = data['cage']
    ci = cage[mask[cage].all(1)]
    ci = ci[distance(xy[ci].mean(1),hull)<0]
    h,k = ci.T
    target,error,family = directions(xy[h],xy[k],field)
    xynew = candidate[:,:2]
    after = wrap(target-np.arctan2(*(xynew[k]-xynew[h]).T[::-1]))
    def stats(a):
        x = np.abs(np.degrees(a))
        return dict(n=len(a),mean=float(x.mean()),p95=float(np.percentile(x,95)),
                    rows=float(x[family==0].mean()),columns=float(x[family==1].mean()))
    delta = norm(candidate[nodes]-p[nodes])
    report = dict(before=stats(error),after=stats(after),gain=float(t),
                  moved=int((delta>1e-6).sum()), peak=float(delta.max()), min_ratio=float(factor.min()))
    print(side,report,flush=True)
    return nodes,candidate[nodes][:,[2,1,0]]*[side,1.,1.],report


def run(args):
    with np.load(args.source,allow_pickle=False) as archive:
        data = dict(archive)
    p = data['world_mm']
    candidate = p.copy()
    angles,hull = field(args.ref,args.source_frame,args.target_frame,args.temple)
    with np.load(args.anchor,allow_pickle=False) as anchor:
        for key in ('q','cage','counts','frame'):
            if not np.array_equal(data[key],anchor[key]):
                raise ValueError(key)
        data['anchor'] = anchor['world_mm']
    import fan
    data['front_field'] = fan.field(args.front,[480,355.6,6.25])
    data['front_gain'] = args.front_gain
    stats = dict(reference='ridge' if args.ref else 'analytic')
    for side in (-1,1):
        nodes,new,r = adjust(data,side,angles,hull,args.strength,args.temple,args.weight)
        candidate[nodes] = new
        stats[str(side)] = r
    del data['anchor'],data['front_field'],data['front_gain']
    moved = np.any(candidate!=p,1)
    fixed = np.r_[data['charts'].ravel(),data['lower'].ravel(),data['contact'].ravel(),
                  data['extra'].ravel(),np.flatnonzero((abs(p[:,0])<=12)|(p[:,1]>=-42))]
    if args.temple:
        fixed = np.r_[data['charts'][:,:9].ravel(),data['lower'][:,:3].ravel(),
                      data['contact'].ravel(),data['extra'].ravel(),np.flatnonzero(abs(p[:,0])<=39)]
    if moved[fixed].any():
        raise ValueError('Unexpected motion on locked geometry')
    affected = data['q'][moved[data['q']].any(axis=1)]
    tris = affected[:,[0,1,2,0,2,3,1,2,3,1,3,0]].reshape(-1,3)
    def crossed(points):
        a,b,c = points[tris].transpose(1,0,2)
        return np.cross(b-a,c-a)
    old,new = crossed(p),crossed(candidate)
    if np.any((new*old).sum(axis=1)<=0.) or not np.isfinite(new).all():
        raise ValueError('Reversed or degenerate triangles')
    if ((new[0::2]*new[1::2]).sum(axis=1)<=0.).any():
        raise ValueError('Folded or flat quad')
    if args.dest.exists() or args.dest.with_suffix('.json').exists():
        raise FileExistsError('Use a new candidate name')
    data['fit'][moved] += (candidate[moved]-p[moved])/data['mm']
    data['world_mm'] = candidate
    with args.dest.open('xb') as f:
        np.savez(f,**data)
    with args.dest.with_suffix('.json').open('x',encoding='utf8') as f:
        json.dump(stats,f,indent=2,allow_nan=False)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('source','dest'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--front',type=Path,required=True)
    parser.add_argument('--front-gain',type=float,default=4.)
    parser.add_argument('--weight',type=float,default=4.)
    parser.add_argument('--anchor',type=Path,required=True)
    parser.add_argument('--ref',type=Path)
    parser.add_argument('--temple',action='store_true')
    parser.add_argument('--source-frame',type=float,nargs=3,default=(249,394,5.05))
    parser.add_argument('--target-frame',type=float,nargs=3,default=(1146,367,5.65))
    parser.add_argument('--strength',type=float,default=2.2)
    run(parser.parse_args())



