"""Translation clearance on frozen triangle surfaces. The mesh stays read-only."""
from calibrate import *
from scipy.spatial import cKDTree

def orient(axis):
    w=np.array(axis,dtype=float)
    w/=np.linalg.norm(w)
    u=np.cross(np.eye(3)[np.argmin(abs(w))],w)
    u/=np.linalg.norm(u)
    return np.stack([u,np.cross(w,u),w],1)

def cross(a,b):
    return a[...,0]*b[...,1]-a[...,1]*b[...,0]

def clearance(v,moving,fixed,direction):
    # At identical projected XY the earliest +Z contact is the minimum
    # signed height difference over each overlap polygon. Height is affine
    # on each triangle. Test projected vertices and all edge crossings.
    axes=orient(direction)
    pts=v@axes
    a,b=pts[moving],pts[fixed]
    def bounds(t):
        high=t.max(1);low=t.min(1)
        center=(low+high)*.5
        return low,high,center[:,:2],((high-low)*.5)[:,:2].max(1)
    lo,hi,u,r=bounds(a);low,high,w,s=bounds(b)
    cand=cKDTree(w).query_ball_point(u,r+s.max()+1e-9,p=np.inf)
    i=np.repeat(np.arange(len(a)),[len(k) for k in cand])
    j=np.array([item for row in cand for item in row],int)
    ok=((lo[i,:2]<=high[j,:2]+1e-9)&(low[j,:2]<=hi[i,:2]+1e-9)).all(1)&(high[j,2]>=lo[i,2]-1e-9)
    i,j=i[ok],j[ok]
    if not len(i):return np.inf,None
    A,B=a[i],b[j]
    lower=np.full(len(i),np.inf);upper=np.full(len(i),-np.inf)
    where=np.zeros((len(i),3))
    def consider(p,q,valid):
        diff=q[:,2]-p[:,2]
        win=valid&(diff<lower)
        where[win]=p[win]
        lower[win]=diff[win]
        np.maximum(upper,np.where(valid,diff,-np.inf),out=upper)
    eps=1e-9
    def inside(x):return (x>=-eps)&(x<=1+eps)
    def divide(a,b):return a/np.where(abs(b)>1e-13,b,1.)
    for X,Y in [(A,B),(B,A)]:
        h,k,l=Y.transpose(1,0,2);e=k-h;f=l-h
        det=cross(e,f)
        for p in X.transpose(1,0,2):
            t=divide(cross(p-h,f),det);z=divide(cross(e,p-h),det)
            valid=(abs(det)>1e-13)&inside(t)&inside(z)&inside(t+z)
            q=h+t[:,None]*e+z[:,None]*f
            consider(p,q,valid) if X is A else consider(q,p,valid)
            # Also cover collinear degenerate projections.
            for m in range(3):
                start=Y[:,m];d=Y[:,(m+1)%3]-start
                u=divide(((p-start)[:,:2]*d[:,:2]).sum(1),(d[:,:2]**2).sum(1))
                q=start+d*u[:,None]
                valid=inside(u)&(np.max(abs(q[:,:2]-p[:,:2]),axis=1)<=1e-10)
                consider(p,q,valid) if X is A else consider(q,p,valid)
    for m in range(3):
        p=A[:,m];e=A[:,(m+1)%3]-p
        for n in range(3):
            h=B[:,n];f=B[:,(n+1)%3]-h
            det=cross(e,f)
            t=divide(cross(h-p,f),det);z=divide(cross(h-p,e),det)
            consider(p+t[:,None]*e,h+z[:,None]*f,(abs(det)>1e-13)&inside(t)&inside(z))
    if ((upper>=0)&(lower<=0)).any():return 0.,None
    if not np.any((lower>=0)&np.isfinite(lower)):return np.inf,None
    k=np.argmin(np.where(lower>=0,lower,np.inf))
    p=where[k]@axes.T
    return lower[k],(moving[i[k]],fixed[j[k]],p,p+lower[k]*axes[:,2])

def test():
    A=np.array([[0,0,0],[3,0,0],[0,3,0]],float)
    B=np.array([[2,-1,1],[4,-1,1],[2,3,5]],float)
    a,b=np.array([[0,1,2]]),np.array([[3,4,5]])
    axis=[0,0,1]
    for off,expected in [(0,2),(-2.5,0),(-10,np.inf)]:
        v=np.vstack((A,B+[0,0,off]))
        np.testing.assert_allclose(clearance(v,a,b,axis)[0],expected)
        R=matrix(43.,-12.,9.)
        np.testing.assert_allclose(clearance(v@R,a,b,axis@R)[0],expected)
    for face in [A,A[:,[0,2,1]]]:
        np.testing.assert_allclose(clearance(np.vstack((face,face+[0,0,7.])),a,b,axis)[0],7.-face[:,2].max())
    assert np.isinf(clearance(np.vstack((A,B+[10.,0,0])),a,b,axis)[0])

def main(app,base,sel,out):
    test()
    v,skin,ball,g,_,_=load(app,base,sel)
    dense=np.fromfile(app/'dense.raw','<f4').reshape(3,101,len(v),3)[0]
    data=list(csv.DictReader((out/'triangulation.csv').open()))
    scale=json.loads((out/'scale.json').read_text())['model_mm_per_u']
    with (out/'clearance.csv').open('w',newline='') as file:
        w=csv.writer(file)
        w.writerow('side blink direction gap_u gap_model_mm fraction_of_virtual_vector region moving_triangle fixed_triangle start_x start_y start_z end_x end_y end_z'.split())
        for side,tag in [('L','left_eye'),('R','right_eye')]:
            group=g[tag][ball].all(1)
            assert group.sum()==len(ball)//2
            row=next(x for x in data if x['fit']=='pooled' and x['mode']=='free' and x['side']==side)
            delta=np.array([float(row["d"+k+'_u']) for k in 'xyz'])
            for phase in range(101):
                vertices=dense[phase].astype(float)
                for label,vec in [('front',[0,0,1]),('virtual',delta)]:
                    gap,record=clearance(vertices,ball[group],skin,vec)
                    if record is None:raise ValueError((side,phase,label,gap))
                    a,b,p,q=record
                    # Check that both witnesses lie in their original triangle.
                    for tri,point in [(vertices[a],p),(vertices[b],q)]:
                        uv=np.linalg.lstsq((tri[1:]-tri[0]).T,point-tri[0],rcond=None)[0]
                        np.testing.assert_allclose(uv@(tri[1:]-tri[0])+tri[0],point,atol=1e-7)
                        assert min(*uv,1.-uv.sum())>=-1e-7
                    region='socket' if g['eye_sockets'][b].any() else 'skin'
                    part=gap/np.linalg.norm(vec) if label=='virtual' else ''
                    w.writerow([side,phase,label,gap,gap*scale,part,region,' '.join(map(str,a)),' '.join(map(str,b)),*p,*q])
                    if phase%50==0:print(side,phase,label,round(gap*scale,4),region)
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
