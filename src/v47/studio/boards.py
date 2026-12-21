"""Orthographic mesh diagnostics. No photographs or textures."""
from sections import *
def depth(v,f):
    pts=v[f]
    lo=np.maximum(np.ceil(pts[:,:,:2].min(1)),0).astype(int)
    hi=np.minimum(np.floor(pts[:,:,:2].max(1)),[w-1,h-1]).astype(int)
    dx,dy=np.maximum(0,hi+1-lo).T
    n=dx*dy
    idx=np.repeat(np.arange(len(n)),n)
    j=np.arange(len(idx))-np.repeat(n.cumsum()-n,n)
    x=lo[idx,0]+j%dx[idx]
    y=lo[idx,1]+j//dx[idx]
    a,b,c=pts.transpose(1,0,2)
    e,g=b-a,c-a
    det=e[:,0]*g[:,1]-e[:,1]*g[:,0]
    det[abs(det)<1e-10]=np.nan
    X,Y=x-a[idx,0],y-a[idx,1]
    u=(X*g[idx,1]-Y*g[idx,0])/det[idx]
    t=(Y*e[idx,0]-X*e[idx,1])/det[idx]
    z=a[idx,2]+u*e[idx,2]+t*g[idx,2]
    keep=(u>=0)&(t>=0)&(u+t<=1)
    result=np.full((h,w),-np.inf)
    np.maximum.at(result,(y[keep],x[keep]),z[keep])
    return result


w,h=510,350
pts=json.loads((root/'registry.json').read_text())['points']
bands=np.array(chart[0][4])
lines=[(bands[1,:21],teal),(bands[1,20:],orange),
       (bands[2,:21],teal),(bands[2,22:],orange),
       ([pts[i]['packed'] for i in range(197,189,-1)],'#eb59a4')]
q=Q[((mask[Q]&1)>0).all(1)]
edges=np.unique(np.sort(np.stack([q,np.roll(q,-1,axis=1)],2).reshape(-1,2),axis=1),axis=0)
def view(v,yaw,center,span):
    rad=np.deg2rad(yaw);c,s=np.cos(rad),np.sin(rad)
    p=(v-center)@np.array([[c,0,-s],[0,-1,0],[s,0,c]])
    scale=w/span
    p[:,:2]=p[:,:2]*scale+[w*.5,h*.5]
    a=depth(p,F[skin]);b=depth(p,F[globe])
    def shade(z,color):
        y,x=np.gradient(np.where(np.isfinite(z),z*scale,0))
        light=(.82+.36*x+.44*y)/np.sqrt(1+x*x+y*y)
        return np.where(np.isfinite(z[:,:,None]),np.array(color)*(.51+.49*light.clip(0,1))[:,:,None],[29,40,55])
    skinrgb=shade(a,[239,235,230]);eyergb=shade(b,[162,201,242])
    z=np.maximum(a,b)
    clay=np.where((a>=b)[:,:,None],skinrgb,eyergb)
    ghost=np.where(np.isfinite(b[:,:,None]),.42*clay+.58*eyergb,clay)
    def trace(e,rgb,color,thick=False,hidden=False):
        ab=p[e];ok=(ab[:,:,:2].max(1)>=0).all(1)&(ab[:,:,:2].min(1)<[w,h]).all(1)
        if not ok.any():return
        l,r=ab[ok].transpose(1,0,2)
        count=np.ceil(2*np.linalg.norm((r-l)[:,:2],axis=1)).astype(int)+1
        idx=np.repeat(np.arange(len(l)),count)
        t=(np.arange(len(idx))-np.repeat(count.cumsum()-count,count))/count[idx]
        xx,yy,d=(l[idx]+(r-l)[idx]*t[:,None]).T
        x,y=np.rint([xx,yy]).astype(int)
        keep=(x>1)&(x<w-2)&(y>1)&(y<h-2)
        x,y,d=x[keep],y[keep],d[keep]
        valid=(d>=z[y,x]-(.48 if thick else .19))|hidden
        x,y=x[valid],y[valid]
        if thick:
            from PIL.ImageColor import getrgb
            for j,k in [(0,0),(1,0),(-1,0),(0,-1),(0,1)]:rgb[y+j,x+k]=getrgb(color)
        else:rgb[y,x]=.38*rgb[y,x]+.62*np.array([32,34,40])
    white=Image.fromarray(clay.astype('uint8'))
    trace(edges,clay,None)
    for ids,color in lines:
        for rgb,hidden in [(clay,False),(ghost,True)]:
            trace(np.stack([ids[:-1],ids[1:]],1),rgb,color,True,hidden)
    return [Image.fromarray(rgb.astype('uint8')) for rgb in [clay,ghost]]+[white]
for i,v in enumerate(frames):
    boards=[Image.new('RGB',(1590,886),bg) for _ in range(3)]
    for j,(angle,center,span,name) in enumerate([(0,[49,0,0],74,'正面'),(-45,[49,0,0],74,'斜侧'),(-90,[45,0,-6],67,'侧面'),(0,[30,-5,0],30,'内眼角'),(0,[69,-4,0],32,'外眼角'),(0,None,0,'中央剖面')]):
        images=view(v,angle,center,span) if center else [section(measure(v,44.501227),w,h)]*3
        for k,board in enumerate(boards):
            x=15+525*(j%3);y=68+405*(j//3)
            label(ImageDraw.Draw(board),x,y,name,20,muted)
            board.paste(images[k],(x,y+36))
    for k,board in enumerate(boards):
        label(ImageDraw.Draw(board),15,12,f'14.47   /   L     闭眼 {25*i}%    ·    '+['四边形布线','眼球透视 · 辅助线穿透显示','白模 · 蓝色眼表'][k],28)
        board.save(out/f'{["wire","ghost","clay"][k]}{25*i}.png')
