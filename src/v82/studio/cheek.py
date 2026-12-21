"""Fit lateral cage directions to a registered front wire drawing.
Only projected positions on the existing front surface can move.
"""
from pathlib import Path
import argparse
from scipy.ndimage import binary_dilation, label, find_objects
from scipy.interpolate import RegularGridInterpolator
from scipy.spatial import ConvexHull
import json
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter
from scipy.sparse import coo_matrix, hstack, vstack, diags, block_diag
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

def wrap(x):
    return (x+np.pi/2)%np.pi-np.pi/2


def ink(path,frame):
    """Identify two local families of dark lines using ridge normals."""
    image = np.asarray(Image.open(path).convert('RGB'),float)
    if image.shape != (803,914,3):
        raise ValueError('Expected calibrated full front frame')
    screen_y,screen_x = np.indices(image.shape[:2])
    cx,cy,scale = frame
    side = np.where(screen_x>cx,1,-1)
    x = (screen_x-cx)/scale
    y = (cy-screen_y)/scale
    r,g,b = image.transpose(2,0,1)
    red = (r-g>58)&(r-b>35)&(r<200)&(g<40)
    cc,n = label(binary_dilation(red,iterations=2))
    regions = {}
    for k,bb in enumerate(find_objects(cc)):
        yy,xx = np.where((cc==k+1)&red)
        if len(xx)<100 or abs(xx.mean()-cx)<scale*20:
            continue
        s = int(np.sign(xx.mean()-cx))
        key = 'brow' if yy.mean()<cy else 'cheek'
        xy = np.c_[x[yy,xx]*s,y[yy,xx]]
        regions[s,key] = ConvexHull(xy).equations
    if len(regions)!=4:
        raise ValueError("Need two lateral brow and two cheek marks")
    x *= side
    gray = image.mean(2)
    sigma = 1.7
    xx,yy,xy = [gaussian_filter(gray,sigma,order=o) for o in [(0,2),(2,0),(1,1)]]
    # Reflect the left eye, invert screen Y to positive-up world Y.
    theta = wrap(.5*np.arctan2(-2*side*xy,xx-yy)+np.pi/2)
    strength = np.hypot(xx-yy,2*xy)
    chroma = gaussian_filter(np.ptp(image,2),1.9)
    ok = (chroma < 25)&(strength>0.65)&(xx+yy>strength*.72)
    ok &= (x>21)&(x<58)&(y<24)&(y>-28)
    return np.c_[x[ok],y[ok]],theta[ok],strength[ok],regions

def field(path, frame):
    pts,a,w,regions = ink(path,frame)
    tree = cKDTree(pts)
    # Estimate two unoriented tangent families at both temples together.
    X,Y = np.arange(21.,59.,1.6),np.arange(-27.,29.,1.6)
    angles = np.zeros((len(X),len(Y),2))
    for i,x in enumerate(X):
        for j,y in enumerate(Y):
            idx = tree.query_ball_point([x,y],5.6)
            local = a[idx]
            weight = np.minimum(w[idx],2.)*np.exp(-.5*(((pts[idx]-[x,y])/2.45)**2).sum(1))
            for family,start in enumerate((-.44 if y>0 else -.17,1.39 if y>0 else 1.58)):
                t = start
                for sigma in (.38,.29,.23,.21):
                    d = wrap(local-t)
                    g = weight*np.exp(-.5*(d/sigma)**2)
                    t += float(d@g)/(g.sum()+1)
                    t = np.clip(t,start-.54,start+.54)
                angles[i,j,family] = t
    return RegularGridInterpolator((X,Y),gaussian_filter(angles,(.87,.87,0)),bounds_error=False,
                                   fill_value=None),regions


def distance(xy,hull):
    return np.max(xy@hull[:,:2].T+hull[:,2],axis=1)


def norm(v):
    return np.linalg.norm(v,axis=-1)


def trace_surface(p,triangles):
    v = p[triangles]
    n = np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0])
    front = n[:,2]>.07*norm(n)
    v = v[front]
    tree = cKDTree(v[:,:,:2].mean(1))
    def sample(xy):
        out = []
        for k in range(0,len(xy),500):
            r = xy[k:k+500]
            ids = tree.query(r[:,:2],k=64)[1]
            a,b,c = np.moveaxis(v[ids],2,0)
            b,c = b-a,c-a
            dx,dy = (r[:,None,:2]-a[:,:,:2]).transpose(2,0,1)
            det = b[:,:,0]*c[:,:,1]-b[:,:,1]*c[:,:,0]
            u = (dx*c[:,:,1]-dy*c[:,:,0])/det
            w = (b[:,:,0]*dy-b[:,:,1]*dx)/det
            z = a[:,:,2]+u*b[:,:,2]+w*c[:,:,2]
            ok = (u>=-1.e-7)&(w>=-1.e-7)&(u+w<=1.0000001)
            out.append(np.where(ok,z,-1e3).max(1))
        return np.concatenate(out)
    return sample


def directions(a,b,angles):
    delta = b-a
    theta = np.arctan2(delta[:,1],delta[:,0])
    candidates = angles((a+b)*.5)
    d = wrap(candidates-theta[:,None])
    choice = np.abs(d).argmin(1)
    chosen = d[np.arange(len(d)),choice]
    return theta+chosen,chosen,choice


def adjust(data,side,name,field,hull,strength):
    p = data['world_mm']
    q = data['q']
    xy = p[:,:2]*[side,1]
    x,y = xy.T
    z = p[:,2]
    # Apply a C1 falloff outside the marked area and near stable regions.
    mask = (x>20)&(x<59)&(z>46)
    mask &= ((y>-.85)&(y<29)) if name=='brow' else ((y<-5.9)&(y>-33))
    mask[data['extra']] = False
    mask[data['contact']] = False
    mask[data['charts'][:,:9]] = False
    mask[data['lower'][:,:3]] = False
    seam = np.zeros(len(p),bool)
    seam[data['contact']] = True
    mask[q[seam[q].any(axis=1)]] = False
    idx = np.flatnonzero(mask)
    inside = distance(xy[idx],hull)
    mask[idx[inside>=8.5]] = False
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
    T,err,family = directions(xy[a],xy[b],field)
    lengths = norm(xy[b]-xy[a]).clip(.12)
    mid = (xy[b]+xy[a])*.5
    def smooth(t):
        t = np.clip(t,0,1)
        return t*t*(3-2*t)
    taper = smooth((8.4-distance(mid,hull))/8.6)
    taper *= smooth((mid[:,1]+.85)/7.2 if name=='brow' else (-mid[:,1]-5.9)/3.8)
    taper *= smooth((mid[:,0]-20)/5)*smooth((59-mid[:,0])/3.6)
    wt = .25*strength*taper*np.sqrt(1.+(err/.77)**2)
    J = diags(wt/lengths)@hstack([diags(-np.sin(T))@free,diags(np.cos(T))@free])
    rhs = wt*np.sin(err)
    # Constrain complete control edges in the two camera tangent planes.
    paths = data['cage'].reshape(-1,4,2)
    if not np.array_equal(paths[:,1:,0],paths[:,:-1,1]):
        raise ValueError('Need contiguous control chords')
    i,j = paths[:,0,0],paths[:,-1,1]
    inside = mask[i]&mask[j]
    i,j = i[inside],j[inside]
    M = coo_matrix((np.tile([-1.,1.],len(i)), (np.repeat(np.arange(len(i)),2),
                    np.c_[i,j].ravel())),shape=(len(i),len(p))).tocsr()[:,nodes]
    nr = np.zeros_like(p)
    np.add.at(nr,tri.ravel(),tn.repeat(3,axis=0))
    dz = -nr[nodes,:2]*[side,1.]/np.maximum(nr[nodes,2:3],1.e-10)
    for profile in (False,True):
        anchor = data['anchor']
        if profile:
            plane,region=data['profile']
            original=anchor[:,[2,1]]
            current=p[:,[2,1]]
        else:
            plane,region=field,hull
            original=anchor[:,:2]*[side,1.]
            current=xy
        target,_,kind=directions(original[i],original[j],plane)
        v=current[j]-current[i]
        error=wrap(target-np.arctan2(v[:,1],v[:,0]))
        gain=strength*smooth((5.-distance((original[i]+original[j])*.5,region))/6.)
        if profile:
            gain*=data['balance']*smooth((x[i]-36.)/5.)
        else:
            gain*=np.where(kind==1,4.6,3.4)
        scale=gain/norm(v).clip(.55)
        A=diags(-scale*np.sin(target))@M
        B=diags(scale*np.cos(target))@M
        if profile:
            A,B=A@diags(dz[:,0]),B+A@diags(dz[:,1])
        J=vstack([J,hstack([A,B])])
        rhs=np.r_[rhs,gain*np.sin(error)]
    # Preserve spacing and keep displacement smooth across fine grid lines.
    L = (D.T@free)[np.unique(edges)]
    regular = vstack([.47*diags(1./lengths)@free, 4.2*L, .056*diags(np.ones(len(nodes)))])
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
    R = vstack([R,.74*hstack([area_jac(delta[:,:,1]),-area_jac(delta[:,:,0])])])
    cx,cy = np.cos(T-err),np.sin(T-err)
    L = diags(1/lengths)@free
    R = vstack([R,.64*hstack([diags(cx)@L,diags(cy)@L])])
    u = spsolve((J.T@J+R.T@R).tocsc(),J.T@rhs)
    dx = u.reshape(2,-1).T*[side,1.]
    rr = norm(dx)*np.maximum(1.,1+1.42*((x[nodes]-39)/14).clip(0,2)**2)
    dx *= (1+(rr/2.15)**4)[:,None]**(-.25)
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
        if norm(candidate[nodes]-p[nodes]).max()>2:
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
    xynew = candidate[:,:2]*[side,1]
    after = wrap(target-np.arctan2(*(xynew[k]-xynew[h]).T[::-1]))
    def stats(a):
        x = np.abs(np.degrees(a))
        return dict(n=len(a),mean=float(x.mean()),p95=float(np.percentile(x,95)),
                    rows=float(x[family==0].mean()),columns=float(x[family==1].mean()))
    delta = norm(candidate[nodes]-p[nodes])
    report = dict(before=stats(error),after=stats(after),gain=float(t),
                  moved=int((delta>1e-6).sum()), peak=float(delta.max()), min_ratio=float(factor.min()))
    print(side,name,report,flush=True)
    return nodes,candidate[nodes],report


def run(args):
    with np.load(args.source,allow_pickle=False) as archive:
        data = dict(archive)
    p = data['world_mm']
    candidate = p.copy()
    angles,regions = field(args.ref,args.frame)
    import jaw
    data['profile']=jaw.field(args.side,[240,398,5.],[1151,372,5.58],True)
    data['balance']=args.balance
    with np.load(args.anchor,allow_pickle=False) as fixed:
        for k in ('q','cage','frame','extra'):
            if not np.array_equal(data[k],fixed[k]): raise ValueError(k)
        data['anchor']=fixed['world_mm']
    stats = {}
    for side in (-1,1):
        for name in ('cheek',):
            nodes,new,r = adjust(data,side,name,angles,regions[side,name],args.strength)
            candidate[nodes] = new
            stats[f'{side}_{name}'] = r
    del data['profile'],data['balance'],data['anchor']
    moved = np.any(candidate!=p,1)
    fixed = np.r_[data['charts'][:,:9].ravel(),data['lower'][:,0].ravel(),
                  data['contact'].ravel(),data['extra'].ravel(),np.flatnonzero(abs(p[:,0])<=20)]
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
    for key in ('source','ref','dest'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--anchor',type=Path,required=True)
    parser.add_argument('--side',type=Path,required=True)
    parser.add_argument('--balance',type=float,default=3.)
    parser.add_argument('--frame',type=float,nargs=3,required=True,metavar=('CX','CY','SCALE'))
    parser.add_argument('--strength',type=float,default=1.35)
    run(parser.parse_args())

