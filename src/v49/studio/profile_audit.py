"""Check visible surface, profile, and ear under matched cameras. No globe translation."""
from calibrate import *
from PIL import Image

def edges(f):
    return np.unique(np.sort(np.stack([f,np.roll(f,1,axis=1)],2).reshape(-1,2),1),axis=0)

def outline(p,e,ys,direction):
    # Intersect the projected mesh edges with sorted scan lines at pixel centers.
    x,y=p[:,:2].T
    i,j=e.T
    a,b=np.searchsorted(ys,y)[e].T
    lo=np.minimum(a,b)
    count=abs(a-b)
    k=np.repeat(np.arange(len(e)),count)
    row=np.arange(len(k))-np.repeat(count.cumsum()-count,count)+lo[k]
    i,j=i[k],j[k]
    z=x[i]+(x[j]-x[i])*(ys[row]-y[i])/(y[j]-y[i])
    result=np.full(len(ys),-np.inf)
    np.maximum.at(result,row,direction*z)
    assert np.isfinite(result).all()
    return direction*result

def depth(p,f,xs,ys):
    # Orthographic visibility at specified samples, including the socket lining.
    out=np.full((len(ys),len(xs)),-np.inf)
    tri=p[f]
    low=tri.min(1);high=tri.max(1)
    keep=(low[:,0]<=xs[-1])&(high[:,0]>=xs[0])&(low[:,1]<=ys[-1])&(high[:,1]>=ys[0])
    for a,b,c in tri[keep]:
        u=b-a;v=c-a
        det=u[0]*v[1]-u[1]*v[0]
        if abs(det)<1e-10:continue
        X=xs[None,:]-a[0];Y=ys[:,None]-a[1]
        s=(X*v[1]-Y*v[0])/det;t=(Y*u[0]-X*u[1])/det
        np.maximum(out,np.where((s>=-1e-9)&(t>=-1e-9)&(s+t<=1+1e-9),a[2]+s*u[2]+t*v[2],-np.inf),out=out)
    return out

def read_marks(im,xy,sign):
    x,y,lo,hi=xy
    # Local maximum negative luminance gradient in a reviewed window.
    # This measures an image boundary, not necessarily the geometric corneal pole.
    ys=np.arange(y-2,y+3)
    dx=np.arange(-4,5)
    gray=im[ys[:,None],x-sign*dx].mean(2)
    grad=-np.diff(gray,axis=1)
    assert np.min(grad.max(1))>15
    edge=x-sign*(dx[grad.argmax(1)]+.5)
    rows=np.arange(lo,hi+1)
    channel=im[rows,:,0]-im[rows,:,2]
    def edge_skin(threshold):
        hits=channel[:,::-sign]>threshold
        assert hits.any(1).all()
        first=hits.argmax(1)-.5
        return first if sign<0 else im.shape[1]-1-first
    return ys,edge,rows,np.array([edge_skin(z) for z in (0,8,16)])

def refine(cam,xyz,uv,groups,train,v,e,rows,xs,sign,weight=1.):
    # Joint camera only. Do not use the eye rows, orbital landmarks or the test rows.
    g=groups[train];p=xyz[train];target=uv[train]
    unique,idx,count=np.unique(g,return_inverse=True,return_counts=True)
    w=np.sqrt(1/(len(unique)*count[idx]))
    k=cam[2]
    def residual(t):
        delta=project(p,t)[:,:2]-target
        surf=outline(project(v,t),e,rows,sign)-xs
        a=delta/np.sqrt(np.maximum(1,np.linalg.norm(delta,axis=1)/(4*k)))[:,None]
        b=surf/np.sqrt(np.maximum(1,abs(surf)/(3*k)))
        return np.r_[(a*w[:,None]).ravel(),b*weight/np.sqrt(len(rows))]
    init=cam.copy()
    prior=np.array([*cam[:3],sign*90.,0.,0.])
    bound=np.array([45.,45.,k*.2,22.,15.,12.])
    return least_squares(residual,init,bounds=(prior-bound,prior+bound),max_nfev=45).x

def main(app,base,sel,out,refs):
    v,skin,ball,g,groups,ids=load(app,base,sel)
    cfg=json.loads((out/'windows.json').read_text(encoding='utf-8-sig'))
    cameras=json.loads((out/'cameras.json').read_text())
    markers=json.loads((out/'scale.json').read_text())['markers']
    xml={}
    e=edges(skin)
    # Crop optimization edges only; final metrics use all edges.
    opt=e[(v[e,2].max(1)>-30)&(v[e,1].min(1)<15)]
    with (out/'profile.csv').open('w',newline='') as file,(out/'samples.csv').open('w',newline='') as pixels:
        writer=csv.writer(file);sample=csv.writer(pixels)
        writer.writerow('view mode yaw pitch roll test_face_mae test_profile_mae test_profile_p95 test_ear_mae brow_mae eye_mae visible_dx_forward pole_dx_forward pole_dy rows_visible max_visible_span'.split())
        sample.writerow('view mode y photo_edge projected_eye visible_span'.split())
        for key,start,uv,sig in inputs(app,base,out):
            if key not in cfg:continue
            sign=1 if start[3]>0 else -1
            side='right' if sign>0 else 'left'
            apex=markers[side]['packed'][2]
            im=np.array(Image.open(next(refs.glob('*/'+key+'*.png'))).convert('RGB')).astype(float)
            ys,edge,rows,contours=read_marks(im,cfg[key],sign)
            xs=contours[1]
            hold=np.arange(len(rows))%2==1
            c=cameras[key]
            train=np.array(c['train'])
            test=np.array(c['test'])
            assert not set(train)&set(test)
            mask=visible(project(v,start),skin,ids)&(sig<4)&(ids>=0)
            modes={k:np.array(a) for k,a in c['cameras'].items()}
            original=train.copy()
            def solve(idx,weight):
                free=fit(start,v[ids],uv,groups,np.isin(np.arange(len(ids)),idx),'free')
                return refine(free,v[ids],uv,groups,idx,v,opt,rows[~hold],xs[~hold],sign,weight)
            for _ in range(6):
                new=solve(train,1.)
                seen=visible(project(v,new),skin,ids[train])
                if seen.all():break
                train=train[seen]
            assert seen.all()
            for w,name in [(.5,'light'),(1.,'joint'),(2.,'heavy')]:
                modes[name]=solve(train,w)
            for k in np.unique(groups[train]):modes['omit_'+k]=solve(train[groups[train]!=k],1.)
            xml[key]={'cameras':{},'train':train.tolist(),'eye':np.stack([edge,ys],1).tolist(),
                      'profile':np.stack([xs,rows],1).tolist(),'threshold_spread':float(np.mean(abs(contours[0]-contours[-1])))}
            for mode,cam in modes.items():
                p=project(v,cam)
                if mode in ('joint','light','heavy'):
                    np.testing.assert_allclose(outline(p,opt,rows,sign),outline(p,e,rows,sign))
                surf=outline(p,e,rows,sign)
                dx=abs(surf-xs)[hold]
                err=np.linalg.norm(p[ids,:2]-uv,axis=1)
                vals=[]
                for kind in ['ears','brows','eyes']:
                    j=(groups==kind)&mask
                    if kind=='ears':j=j&np.isin(np.arange(len(ids)),test)
                    vals.append(err[j].mean() if j.any() else '')
                x0=cfg[key][0]
                xx=x0+np.arange(-54*8,54*8+1)/8
                front=ball[(sign*v[ball,0]<0).all(1)]
                visible_eye=depth(p,front,xx,ys)>depth(p,skin,xx,ys)
                spans=visible_eye.sum(1)/8
                residual=[]
                for y,observed,row,width in zip(ys,edge,visible_eye,spans):
                    bound=''
                    if row.any():
                        bound=sign*(sign*xx[row]).max()
                        residual.append(sign*(bound-observed))
                    sample.writerow([key,mode,y,observed,bound,width])
                pole=sign*(p[apex,0]-np.median(edge))
                med=float(np.median(residual)) if residual else ''
                writer.writerow([key,mode,*cam[3:],err[test].mean(),dx.mean(),np.percentile(dx,95),*vals,med,pole,p[apex,1]-ys.mean(),len(residual),max(spans)])
                xml[key]['cameras'][mode]=cam.tolist()
                if mode in ('prior','free','joint'):
                    print(key,mode,'yaw face outline visible dx pole dx dy',np.round([cam[3],err[test].mean(),dx.mean(),med if residual else np.nan,pole,p[apex,1]-ys.mean()],2))
    assert xml.keys()==cfg.keys()
    (out/'profile.json').write_text(json.dumps(xml,indent=1))
if __name__=='__main__':main(*map(Path,sys.argv[1:]))
