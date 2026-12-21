"""Engineering sheet and local mesh layers. Requires the v48 section utilities."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v48/studio'))
import panels as lib
from panels import *
from calibrate import project
from PIL import ImageColor
import os
refs=Path(sys.argv[8])
meta=json.loads((out/'scale.json').read_text())
mm=meta['model_mm_per_u']
metrics=list(csv.DictReader((out/'metric.csv').open()))
gaps=list(csv.DictReader((out/'clearance.csv').open()))
cams=json.loads((out/'cameras.json').read_text())
profile_data=json.loads((out/'profile.json').read_text())
stats=list(csv.DictReader((out/'profile.csv').open()))
def mark(draw,p,r,color):
    x,y=p
    draw.ellipse([x-r,y-r,x+r,y+r],fill=color)
def shade(z,k,rgb):
    dy,dx=np.gradient(np.where(np.isfinite(z),z*k,0))
    value=np.clip((.76+.48*dy+.38*dx)/np.sqrt(1+dy**2+dx**2),0,1)
    return np.array(rgb)*(.44+.56*value[:,:,None])
def render(p,side,w,h,k,xray):
    lib.w,lib.h=w,h
    a=lib.depth(p,F[skin|socket])
    near=globe&(np.sign(frames[0,F,0])==side).all(1) if side else globe
    b=lib.depth(p,F[near])
    sa=shade(a,k,[189,202,217] if xray else [236,236,234])
    sb=shade(b,k,[108,181,251])
    solid=np.where(np.isfinite(a[:,:,None]),sa,[24,37,53])
    solid=np.where((b>a)[:,:,None],sb,solid)
    if xray:solid=np.where(np.isfinite(b[:,:,None]),solid*.29+sb*.71,solid)
    return Image.fromarray(solid.astype('uint8')),np.maximum(a,b)
def sheet(side):
    tag='L' if side>0 else 'R'
    data=[r for r in metrics if r['version']=='V14.46' and r['side']==tag]
    def value(src,kind,land='',blink=''):
        row=next(r for r in data if r['source']==src and r['quantity']==kind and r['landmark']==land and r['blink']==str(blink))
        return float(row['model_mm']) if row['model_mm'] else None
    def fmt(x):return '—' if x is None else f'{x:.2f}'
    vv=frames[0]
    tip=vv[vv[:,2].argmax()]
    C=tip+np.array([value('placement','center_'+k) for k in 'xyz'])/mm
    R=value('placement','radius')
    A=vv[meta['markers']['left' if side>0 else 'right']['packed'][2]]
    board=Image.new('RGB',(1660,1228),bg)
    d=ImageDraw.Draw(board)
    label(d,28,17,'芽   /   V14.46　眼球安装与包裹     '+('左眼' if side>0 else '右眼'),32)
    label(d,1063,26,'V14.49   ·   GNM 模型毫米   /   前方 ←',23,blue)
    k=2.22*mm
    base_y=332.
    pos=(vv-tip)*[-k,-k,k]+[0,base_y,0]
    pos[:,0]=45-(vv[:,2]-tip[2])*k
    pos[:,2]=side*vv[:,0]
    im,_=render(pos,side,540,510,k,True)
    draw=ImageDraw.Draw(im)
    def headxy(p):return (45-(p[2]-tip[2])*k,base_y-(p[1]-tip[1])*k)
    np.testing.assert_allclose(pos[:,:2],np.array([headxy(p) for p in vv]))
    for x0,color in [(C[0],fg),(.001,muted)]:
        for p,q in cross(vv,F[skin],x0):draw.line([headxy(p),headxy(q)],color,1)
    x,y=headxy(C)
    dash(draw,(0,y),(540,y),gold);dash(draw,(x,0),(x,510),gold)
    mark(draw,(x,y),4,gold)
    for name,off in [('N',(-46,17)),('B',(27,-33)),('M',(33,13)),('A',(-45,-22))]:
        pt=tip+np.array([value('landmarks',i,name) for i in 'xyz'])/mm
        at=headxy(pt);target=np.array(at)+off
        draw.line([at,tuple(target)],blue if name=='A' else fg,2)
        mark(draw,at,4,blue if name=='A' else fg)
        draw.rectangle([*(target-11),*(target+11)],panel)
        label(draw,target[0]-7,target[1]-13,name,18)
    board.paste(im,(24,81))
    d.rounded_rectangle([580,81,1080,591],14,panel)
    label(d,605,100,'球心 C 相对锚点',24)
    label(d,841,103,'前后         上下',21,muted)
    for j,(name,text) in enumerate(zip('BNMAT',['眉弓表面','鼻梁凹点','面颊表面','角膜前极','鼻尖'])):
        top=157+46*j
        label(d,605,top,name+'   '+text,21)
        for l,axis in enumerate(['front','up']):
            label(d,823+116*l,top,f"{value('landmarks','center_'+axis,name):+.2f}",21,blue)
    d.line([605,404,1050,404],muted)
    label(d,605,425,'巩膜拟合半径     '+fmt(R)+' mm',22)
    label(d,605,475,'轴向前突            '+fmt(value('placement','protrusion'))+' mm',22)
    label(d,605,539,'正值向前或向上。B、M 取表面代理点。',19,muted)
    d.rounded_rectangle([1096,81,1636,591],14,panel)
    label(d,1120,100,'眼球沿正前方至首次接触',24)
    rows=[r for r in gaps if r['side']==tag and r['direction']=='front']
    val=np.array([float(r['gap_model_mm']) for r in rows])
    x=1180+np.arange(len(val))*4
    for line in range(4):
        y=395-line*71
        d.line([1180,y,1580,y],'#425165')
        label(d,1116,y-15,'%.1f'%(line*.2),18,muted)
    points=list(zip(x,395-val*355))
    d.line(points,blue,3)
    for i,p in enumerate(points):mark(d,p,6 if i==val.argmin() else 3,gold if i==val.argmin() else blue)
    for i in [0,25,50,75,100]:label(d,x[i]-15,405,rows[i]['blink']+'%',18,muted)
    label(d,1120,462,'最小 %.3f mm   /   闭眼 %s%%'%(val.min(),rows[val.argmin()]['blink']),23,gold)
    label(d,1120,530,'每 1% 采样一次。保持该帧眼睑固定。',19,muted)
    for i,v in enumerate(frames[::2]):
        xbase=24+542*i
        im=Image.new('RGB',(528,466),panel);z=ImageDraw.Draw(im)
        label(z,18,13,['睁眼　0%','半闭　50%','闭眼　100%'][i],23)
        eye,lids=cut(v,C[0],23)
        def xy(pt):return (round(270-(pt[-1]-C[2])*mm*11),round(216-(pt[-2]-C[1])*mm*11))
        poly=list(map(xy,eye))
        z.polygon(poly,'#203d5d');z.line(poly,blue,3)
        for (a,b,r),s,col,fill in zip(lids,[1,-1],[teal,orange],['#205d59','#844729']):
            a=trim(a,s,21);b=trim(b,s,21)
            z.polygon(list(map(xy,np.vstack([a[::-1],b]))),fill)
            z.line(list(map(xy,a)),col,3);z.line(list(map(xy,b)),fg,2)
            if i==2:z.line(list(map(xy,r)),gold,4)
        dash(z,(0,216),(528,216),muted);dash(z,(270,56),(270,380),muted)
        mark(z,(270,216),4,gold)
        z.line([(270,216),(270+R*11,216)],gold,2)
        label(z,287,180,'R %.2f'%R,18,gold)
        x,_=xy(A);dash(z,(x,57),(x,367),blue)
        for u in range(11):
            X=385+11*u
            z.line([(X,46),(X,46-(10 if u%5==0 else 5))],fg,2)
        z.line([385,46,495,46],fg)
        label(z,396,10,'10 mm',17,muted)
        for j,(kind,title) in enumerate([('thickness','法线厚度'),('wrap','眼表间隙')]):
            u,l=[fmt(value(kind,key+('_gap' if kind=='wrap' else ''),blink=50*i)) for key in ['upper','lower']]
            label(z,24,385+j*35,title,19,muted);label(z,182,385+j*35,'上 '+u,19,teal);label(z,344,385+j*35,'下 '+l,19,orange)
        board.paste(im,(xbase,610))
    label(d,27,1097,'上睑',20,teal);label(d,117,1097,'下睑',20,orange);label(d,207,1097,'内壁',20);label(d,298,1097,'眼表与前极线',20,blue)
    label(d,513,1097,'闭合带 '+fmt(value('wrap','band_width',blink=100))+' mm',20,gold)
    label(d,795,1097,'剖面穿过球心。法线厚度取邻近固定皮肤点，未命中记为 —。',20,muted)
    label(d,27,1160,'从原始 GNM 模型恢复比例   1 u = %.6f mm。图中为模型尺寸，人物实际物理尺度未验证。'%mm,20,muted)
    board.save(out/('metric'+tag+'.png'))

def layers():
    state={}
    for key,entry in cams.items():
        side=key in profile_data
        camset=profile_data[key]['cameras'] if side else entry['cameras']
        path=next(refs.glob('*/'+key+'*.png'))
        source=os.path.relpath(path,out).replace(os.sep,'/')
        shape=Image.open(path).size
        W,H=(shape[0],300 if key.startswith('01') else shape[1])
        state[key]={'src':source,'width':W,'height':H,'planes':[]}
        for mode in ('prior','joint' if side else 'free'):
            cam=camset[mode]
            mag=3
            v=frames[0]
            p=project(v,cam)
            p[:,:2]=(p[:,:2]+.5)*mag-.5
            im,zz=render(p,0,W*mag,H*mag,cam[2]*mag,False)
            im.putalpha(Image.fromarray(np.isfinite(zz).astype('uint8')*255))
            im.save(out/(key+'_'+mode+'.png'))
            state[key]['planes'].append({'key':mode,'yaw':cam[3]})
            if side:
                r=next(t for t in stats if t['mode']==mode and t['view']==key)
                state[key]['planes'][-1].update(edge=float(r['visible_dx_forward']),face=float(r['test_face_mae']),outline=float(r['test_profile_mae']))
                state[key]['eye']=profile_data[key]['eye']
                state[key]['profile']=profile_data[key]['profile']
    (out/'layers.js').write_text("const data="+json.dumps(state,ensure_ascii=True)+";\n")
def compare():
    # Independent white-model projections. No photographic data is rasterized.
    img=Image.new('RGB',(1410,940),bg)
    d=ImageDraw.Draw(img)
    label(d,24,14,'V09B   /   封图侧位　·　同一个白模，两种相机',28)
    label(d,24,58,'蓝色为眼球可见面　　橙线为参考图眼前缘　　黄线为参考图下脸轮廓　　紫点为参考图耳部 GLR 观测',18,muted)
    key='01_02'
    doc=profile_data[key]
    rec=json.loads((root/'registry.json').read_text())['points'][:729]
    uv=np.median([np.load(p)['uv'] for p in out.glob(key+'_*.glr.npz')],axis=0)
    for i,mode in enumerate(['prior','joint']):
        cam=doc['cameras'][mode]
        row=next(r for r in stats if r['mode']==mode and r['view']==key)
        start=26+i*693
        label(d,start,102,('原机位' if not i else '非眼部重标定')+'　%.1f°'%cam[3],21)
        mag=3
        def px(t):return tuple((np.array(t)-[105,39])*mag+1)
        p=project(frames[0],cam)
        p[:,:2]=(p[:,:2]-[105,39])*mag+1
        im,_=render(p,0,665,685,cam[2]*mag,False)
        z=ImageDraw.Draw(im)
        for j,r in enumerate(rec):
            if r['group']=='ears' and r['packed']>=0 and frames[0,r['packed'],0]>0:
                mark(z,px(uv[j]),4,'#bc86fa')
        z.line(list(map(px,doc['profile'])),gold,3)
        z.line(list(map(px,doc['eye'])),'#ff6542',4)
        img.paste(im,(start,144))
        label(d,start,844,'耳区留点  %.2f px      下脸轮廓  %.2f px      眼前缘  %+.2f px'%tuple(float(row[k]) for k in ['test_ear_mae','test_profile_mae','visible_dx_forward']),19)
    label(d,26,895,'眼前缘负值代表偏后。重标定不使用眼区点。参考图亮度边界与角膜前极可能有偏差。',18,muted)
    img.save(out/'compare.png')
if __name__=='__main__':
    sheet(1);sheet(-1)
    compare()
    layers()
