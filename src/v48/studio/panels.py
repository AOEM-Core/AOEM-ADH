"""Actual mesh projections and independent surface cuts. Front is left."""
from normal_probe import *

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



w,h=556,560
assets=Path(sys.argv[6])
old=np.fromfile(sys.argv[7],'<f4').reshape(3,101,n,3)[0,::50].astype(float)
def cross(v,f,x):
    t=v[f];m=t[:,:,0]>x
    a=t[m.any(1)&~m.all(1)];b=np.roll(a,1,1)
    ok=(a[:,:,0]>x)!=(b[:,:,0]>x)
    a=a[ok];b=b[ok]
    return (a+(b-a)*((x-a[:,0])/(b[:,0]-a[:,0]))[:,None]).reshape(-1,2,3)
def center(p):
    t=np.linalg.lstsq(np.c_[2*p,np.ones(len(p))],(p*p).sum(1),rcond=None)[0]
    return t[:3]
def profile(head,nose,scale,side):
    v,f=head
    p=(v-nose)*scale
    xyz=np.c_[48-p[:,2]*3.36,353-p[:,1]*3.36,side*p[:,0]]
    Z=depth(xyz,f)
    y,x=np.gradient(np.where(np.isfinite(Z),Z*3.36,0))
    light=np.clip((.75+.42*x+.49*y)/np.sqrt(1+x*x+y*y),0,1)
    color=np.array([129,146,167])*(.39+.61*light[:,:,None])
    return Image.fromarray(np.where(np.isfinite(Z[:,:,None]),color,[25,39,56]).astype('uint8'))
def dash(d,a,b,c):
    t=np.array(b)-a
    for j in range(0,100,3):d.line([tuple(a+t*j/100),tuple(a+t*(j+1.5)/100)],c,1)
def paint(head,eye,layers,nose,sc,side,C,apex,result,probes,zoom):
    im=Image.new('RGB',(w,h),panel) if zoom else profile(head,nose,sc,side)
    d=ImageDraw.Draw(im)
    axis=C if C is not None else apex
    ref=axis if zoom else nose
    factor=sc*(14.4 if zoom else 3.36)
    def xy(a):
        y,z=(a[-2:]-ref[-2:])*factor
        return (int((264 if C is not None else 181)-z) if zoom else int(48-z),int((275 if zoom else 353)-y))
    def lines(seg,color,width=1):
        for a,b in seg:d.line([xy(a),xy(b)],color,width)
    def point(p,c,r=3):
        x,y=xy(p);d.ellipse((x-r,y-r,x+r,y+r),c)
    if not zoom:
        lines(cross(*head,.001), '#7d899d')
    lines(cross(*head,axis[0]),'#c5d3df',2)
    if result:
        ball,lids,t=result
        d.polygon(list(map(xy,ball)),'#203e5c')
        d.line(list(map(xy,ball)),blue,3 if zoom else 2)
        for (a,b,r),c,fill in zip(lids,[teal,orange],['#21645d','#925739']):
            d.polygon(list(map(xy,np.vstack([a[::-1],b]))),fill)
            d.line(list(map(xy,a)),c,3 if zoom else 2)
            d.line(list(map(xy,b)),fg,2)
            if t[8]>0:d.line(list(map(xy,r)),gold,4)
    else:
        lines(cross(*eye,axis[0]),blue,3)
        for layer,c in zip(layers,[teal,orange,muted,muted]):lines(cross(*layer,axis[0]),c,2)
    if C is not None:
        x,y=xy(C)
        dash(d,(0,y),(w,y),'#8798aa');dash(d,(x,0),(x,h),'#8798aa')
        point(C,fg)
    x,y=xy(apex)
    dash(d,(x,0),(x,h),blue)
    point(apex,blue,4)
    if zoom and probes:
        for a in probes:
            if a is None:continue
            p,q,length=a
            d.line([xy(p),xy(q)],fg,2)
            point(p,fg);point(q,fg)
            x,y=xy(p)
            label(d,max(2,x-64),y-16,f'{length:.2f}',17)
    if not zoom:
        d.rectangle((6,4,174,62),panel)
        if C is not None:label(d,14,9,'球心深度  %.2f'%((nose[2]-C[2])*sc),17)
        else:label(d,14,9,'缺少后球面',17)
        label(d,14,36,'前极深度  %.2f'%((nose[2]-apex[2])*sc),17,blue)
    return im
def make(name,side):
    legacy=name in ('D87','V13')
    if legacy:asset=np.load(assets/(name+'.npz'))
    board=Image.new('RGB',(1776,1460),bg);d=ImageDraw.Draw(board)
    label(d,28,15,f'{name}   /   '+('左眼' if side==1 else '右眼')+'    侧位与眼部纵切      前方 ←',32)
    for j,(k,c) in enumerate(zip(['上睑','下睑','眼球前表面','内壁 / 法线','接触带'],[teal,orange,blue,fg,gold])):
        if not legacy or (j==2 or (name=='D87' and j<2)):label(d,30+j*192,76,'━ '+k,21,c)
    label(d,1040,76,('灰虚线  球心轴      ' if name!='D87' else '')+'蓝虚线  眼表前极',21,muted)
    for i in range(3):
        result=probes=None;layers=[]
        if legacy:
            frame=([0,4,7] if name=='D87' else [0,1,2])[i]
            def obj(k):return asset[f'v{k}_{frame}'].astype(float),asset[f'f{k}']
            head=obj(22 if name=='D87' else 3)
            if name=='D87':
                eye=obj(3 if side>0 else 1)
                layers=[obj(j) for j in ([14,15,17,18] if side>0 else [12,13,19,20])]
                c=None
            else:
                eye=obj(2 if side>0 else 1)
                e=eye[0];c=center(e[e[:,2]<e[:,2].mean()+1])
            e=eye[0]
            caption=f'原动画  F{asset["times"][frame]:g}'
        else:
            v=(old if name=='V14.46' else frames[::2])[i]
            head=(v,F[skin]);eye=(v,F[globe])
            ids=np.frombuffer(raw,'<i4',n,16+16*m+4*np.frombuffer(raw,'<i4',4)[3])
            posterior=v[(ids>0)&(side*v[:,0]>0)]
            c=center(posterior[posterior[:,2]<=posterior[:,2].mean()+3])
            e=v[g['eye_exteriors']&(v[:,0]*side>0)]
            _,r,_=list(strips(root))[int(side<0)]
            probes=[probe(v,r,1,9,4),probe(v,r,-1,8,6)]
            caption=f'闭眼 {50*i}%'
        if c is not None:
            c=np.array(json.loads((assets/(('V13' if name=='V13' else 'V46')+('L' if side==1 else 'R')+'.json')).read_text())['estimated_center_world'])
        if i==0:
            a=head[0][np.unique(head[1])]
            nose=a[a[:,2].argmax()]
            sc=100/(a[:,1].max()-nose[1])
            C=c;apex=e[e[:,2].argmax()]
        if not legacy:
            assert np.allclose(c,C) and np.array_equal(apex,e[e[:,2].argmax()])
            result=measure(v,C[0])
            ball,full=cut(v,C[0],23)
            result=ball,[(trim(a,s,21),trim(b,s,21),r) for s,(a,b,r) in zip([1,-1],full)],result[2]
        left=28+582*i
        label(d,left,125,'0%d     '%(i+1)+['睁眼','近半闭' if legacy else '半闭','闭眼'][i]+'      '+caption,24)
        for zoom in [False,True]:
            board.paste(paint(head,eye,layers,nose,sc,side,C,apex,result,probes,zoom),(left,765 if zoom else 179))
        if result:
            vals=result[2]
            label(d,left,1338,f'球隙  {vals[2]:.2f} / {vals[5]:.2f}     接触宽度  {vals[8]:.2f}',20)
        else:label(d,left,1338,'角膜片切面 · 无完整眼球' if name=='D87' else '原始头部与眼球网格交线',20)
    label(d,28,1393,'鼻尖到头顶高归一为 100。上排为侧影叠加切面，下排为等比例放大。'+('原动画保留原有眼部运动，虚线取首帧。' if legacy else '白色短线为邻近固定材质点法线的侧投影，数值为三维长度，单位同模型。'),19,muted)
    board.save(out/(name+('L' if side>0 else 'R')+'.png'))
for side in [1,-1]:
    if __name__=='__main__':
        for name in ['V14.48','V14.46','V13','D87']:make(name,side)
