"""Match the direction of the exposed eyelid rim and two adjacent rows in profile."""
import argparse
from pathlib import Path
import json
import numpy as np
from PIL import Image
from scipy.interpolate import UnivariateSpline, CubicHermiteSpline
from scipy.ndimage import map_coordinates
from scipy.sparse import coo_matrix, diags, eye, kron, vstack
from scipy.sparse.linalg import spsolve


def read_guides(image,config):
    # Pixel units are used solely to estimate slopes and relative heights.
    cfg=json.loads(config.read_text(encoding='utf-8-sig'))
    a=np.asarray(Image.open(image).convert('RGB'),float)
    if a.shape[:2]!=tuple(cfg['shape']):
        raise ValueError('Calibration does not match reference')
    i,j,k,l=cfg['roi']
    r,g,b=a[j:l,i:k].transpose(2,0,1)
    cyan=(np.minimum(g,b)-r>28)&(np.arange(len(r))[:,None]+j>=cfg['split_y']-30)
    orange=(r-g>22)&(r-b>22)
    curves=[[],[],[]]
    for col in range(r.shape[1]):
        y=np.flatnonzero(cyan[:,col])
        if y.size:
            group=y[y>y.max()-12]
            if group.size>=2 and (group.mean()+j>cfg['split_y'] or col>.72*r.shape[1]):
                curves[0].append((col,group.mean()))
        y=np.flatnonzero(orange[:,col])
        groups=np.split(y,1+np.flatnonzero(np.diff(y)>3)) if len(y) else []
        if len(groups)==2 and min(map(len,groups))>=2:
            for m,group in enumerate(groups[::-1],1):
                curves[m].append((col,group.mean()))
    if min(map(len,curves))<.5*(k-i):
        raise ValueError('Insufficient support for all three paths')
    centre=np.percentile(np.array(curves[0])[:,1],95)
    fields=[]
    for curve in curves:
        x,y=np.array(curve).T
        fx=UnivariateSpline(x/(k-i),(centre-y)/(k-i),s=len(x)*(.004**2))
        fields.append(fx)
    return np.radians(cfg['yaw']),fields


def smooth(a):
    s=np.clip(a,0,1)
    return s*s*(3-2*s)


def basis(x,y,n,scale):
    # Cubic tensor product on arc length and elevation.
    def patch(t):
        u=np.clip(t/scale+n//2,1.001,n-2.001)
        i=np.floor(u).astype(int)
        f=u-i
        weights=np.stack([(1-f)**3,4-6*f*f+3*f**3,
                          1+3*f+3*f*f-3*f**3,f**3],axis=1)/6
        return i[:,None]+np.arange(-1,3),weights
    i,a=patch(x)
    j,b=patch(y)
    col=i[:,None,:]+n*j[:,:,None]
    w=a[:,None,:]*b[:,:,None]
    return coo_matrix((w.ravel(),(np.repeat(np.arange(len(x)),16),col.ravel())),
                         shape=(len(x),n*n)).tocsr()


def fit_side(p,indices,centre,radius,fields,yaw,opt):
    sign=np.sign(centre[0])
    scale=1.2
    n=41
    def project(a):
        return sign*a[...,0]*np.cos(yaw)-a[...,2]*np.sin(yaw)
    def polar(a):
        x,y,z=a.T
        return np.arctan2(sign*x,z)*radius,y
    def spline(a):
        theta,y=polar(a)
        return basis(theta-.56*radius,y,n,scale)
    ref=p[indices]-centre
    u=project(ref[0])
    start=np.argmin(u[15:38])+15
    origin=u[start]
    span=u[64]-origin
    if span<=0:
        raise ValueError('Invalid profile orientation')
    low=np.min(ref[0,:,1])+opt.lift
    A,B=[],[]
    for m,(row,weight) in enumerate(((0,1.),(4,.52),(8,.42))):
        # Stop at the measured turn. Extrapolate the last tangent over
        # only a short arc, then let the bending penalty take over.
        pts=ref[row,16:68]
        t=(project(pts)-origin)/span
        end=1. if not m else .91
        clipped=t.clip(.0,end)
        height=fields[m](clipped)+fields[m].derivative()(end)*np.maximum(0.,t-end)
        target=low+span*height
        # The nasal half turns away from the side camera. Continue the front
        # arc with a Hermite bridge instead of doubling back in projection.
        col=np.arange(16,68)
        stop=start+12
        i=stop-16
        inner=pts[0,1]+[.035,.21,.27][m]
        slope=(target[i+2]-target[i])/2
        nose=CubicHermiteSpline([16,stop],[inner,target[i]],
                                [(-.058,.012,.05)[m],slope])
        target[:i]=nose(col[:i])
        r=np.linalg.norm(pts,axis=1)
        delta=(np.arcsin((target/r).clip(-.95,.95))-np.arcsin(pts[:,1]/r))*radius
        w=weight*(.65+.35*smooth((t+.06)/.16))*smooth((1.23-t)/.19)
        g=spline(pts)
        A.append(diags(w)@g)
        B.append(delta*w)
        # Compare tangents along consecutive real edges as well as heights.
        ws=opt.slope*np.minimum(w[1:],w[:-1])
        A.append(diags(ws)@(g[1:]-g[:-1]))
        B.append(np.diff(delta)*ws)
    M=vstack(A)
    y=np.concatenate(B)
    F=diags([1.,-2.,1.],[0,1,2],shape=(n-2,n))
    G=diags([-1.,1.],[0,1],shape=(n-1,n))
    # Stiffer across the thickness and neighbour rows than along the rim.
    L=kron(eye(n),F.T@F)+3*kron(F.T@F,eye(n))+3*kron(G.T@G,G.T@G)
    H=M.T@M+opt.bend*L+.003*eye(n*n)+.09*kron(G.T@G,eye(n))
    control=spsolve(H.tocsc(),M.T@y)
    xyz=p-centre
    rad=np.linalg.norm(xyz,axis=1)
    theta,h=polar(xyz)
    mask=(rad<radius*2.1)&(theta>-.9*radius)&(theta<radius*2.1)&(abs(h)<radius*1.25)
    q=xyz[mask]
    s=rad[mask]/radius
    lat=np.arcsin(q[:,1]/rad[mask])
    # A shared, smooth angular displacement acts on both lips of the seam.
    # It preserves distance to the measured globe centre on each meridian.
    w=smooth((theta[mask]/radius+.9)/.65)*smooth((2.1-theta[mask]/radius)/.5)
    w*=smooth((2.1-s)/.80)*smooth((1.25-abs(h[mask])/radius)/.68)
    dlat=opt.amount*w*(spline(q)@control)/radius
    changed=np.abs(dlat)>1.e-8
    new=lat+dlat
    k=np.cos(new)/np.maximum(1.e-12,np.cos(lat))
    moved=q*k[:,None]
    moved[:,1]=rad[mask]*np.sin(new)
    ii=np.flatnonzero(mask)[changed]
    result=moved[changed]+centre
    if np.max(abs(np.linalg.norm(result-centre,axis=1)-rad[ii]))>1.e-7:
        raise ValueError('Radius changed')
    print('eye',sign,'start',start,'span',span,'changed',len(ii),
          'peak move',np.linalg.norm(p[ii]-result,axis=1).max())
    return ii,result


def fair_field(points,alignment):
    """Damp alternating tangent changes while fixing the outline and borders."""
    nv,nu=points.shape[:2]
    v,u=np.indices((nv,nu))
    # Penalise third differences. A second difference alone would tend
    # to remove the overall quadratic curvature of the globe.
    def op(n,k):
        return diags(np.diff(np.eye(k+1),n=k,axis=0)[0],np.arange(k+1),
                     shape=(n-k,n))
    interior=(v>=1)&(v<nv-2)&(u>3)&(u<nu-4)
    taper=smooth((u-12)/11)*smooth((nu-4-u)/11)*smooth((nv-3-v)/18)
    free=interior&(taper>0)
    I=eye(nu*nv,format='csr')[:,free.ravel()]
    R=vstack([kron(eye(nv),op(nu,3))*3.5**3,
              kron(op(nv,3),eye(nu))*3.4**3,
              kron(op(nv,1),op(nu,2))*3.1**3,
              kron(op(nv,2),op(nu,1))*3.1**3])
    # Fix the two ends of the aperture and all the shared border points.
    keep=(1+6*smooth((7-v)/8)+15*smooth((v-nv+12)/8))[free]/taper[free]
    T=R@I
    disp=spsolve((T.T@T+diags(keep**2)).tocsc(),-T.T@(R@points.reshape(-1,3)))
    q=points.copy()
    q[free]+=alignment*disp
    return q


def run(opt):
    yaw,fields=read_guides(opt.image,opt.config)
    with np.load(opt.source,allow_pickle=False) as src:
        d=dict(src)
    n,n0,n1=d['counts']
    p=d['world_mm']
    eyes=(p[n:n+n0],p[n+n0:])
    out=p.copy()
    used=set()
    for grid in d['charts']:
        centre=next(a for a in eyes if np.sign(a[:,0].mean())==np.sign(p[grid[0,36],0]))
        rear=centre[centre[:,2]<np.median(centre[:,2])]
        c=np.linalg.lstsq(np.c_[2*rear,np.ones(len(rear))],
                          (rear**2).sum(1),rcond=None)[0][:3]
        r=np.mean(np.linalg.norm(rear-c,axis=1))
        ix,positions=fit_side(p[:n],grid,c,r,fields,yaw,opt)
        if used.intersection(ix):
            raise ValueError('Overlapping eyes')
        used.update(ix)
        out[ix]=positions
    # Slide intermediate columns over the changed surface. Keep every
    # boundary vertex and both contact lips stationary in this step.
    for grid in d['charts']:
        v,u=np.indices(grid.shape,dtype=float)
        taper=smooth((u-19)/32)*smooth((72-u)/19)
        lift=np.maximum(0,np.sin(v*np.pi/52))**1.17*smooth((52-v)/18)
        dx=opt.fan*lift*taper
        if not np.isfinite(dx).all() or np.min(np.diff(u+dx,axis=1))<=.25:
            raise ValueError('Column reversal')
        patch=out[grid]
        moved=np.stack([map_coordinates(axis,[v,u+dx],order=3,mode='nearest')
                        for axis in patch.transpose(2,0,1)],axis=-1)
        patch[dx!=0]=moved[dx!=0]
        out[grid]=fair_field(patch,opt.smoothness)
    if not np.isfinite(out).all():
        raise ValueError('Invalid surface')
    a,b=d['contact']
    gap=np.linalg.norm(out[a]-out[b],axis=1)
    if np.intersect1d(a,b).size or gap.max()>1.e-5 or not np.array_equal(out[n:],p[n:]):
        raise ValueError('Contact or globe failure')
    print('gap',gap.max(),'max contact travel',np.linalg.norm(out[a]-p[a],axis=1).max())
    d['fit']+=(out-p)/d['mm']
    d['world_mm']=out
    with opt.dest.open('xb') as f:
        np.savez(f,**d)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('source','image','config','dest'):
        parser.add_argument(key,type=Path)
    parser.add_argument('--lift',type=float,default=.08)
    parser.add_argument('--amount',type=float,default=1.)
    parser.add_argument('--bend',type=float,default=.018)
    parser.add_argument('--slope',type=float,default=3.5)
    parser.add_argument('--fan',type=float,default=3.45)
    parser.add_argument('--smoothness',type=float,default=.94)
    run(parser.parse_args())
