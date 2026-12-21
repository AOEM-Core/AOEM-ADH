"""Registered landmark audit. Do not use reference-equivalent mm as physical calibration."""
from panels import *
basis=np.load(assets/'D87.npz')['v22_0'].astype(float)
height=basis[:,1].max()-basis[basis[:,2].argmax(),1]
v13=np.load(assets/'V13.npz')
pairs=np.load(sys.argv[8])
def anterior(q,y):
    a,b=q.transpose(1,0,2)
    ok=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[ok],b[ok]
    hits=a+(b-a)*((y-a[:,1])/(b[:,1]-a[:,1]))[:,None]
    return hits[hits[:,2].argmax()]
def anchor(q,span,nose,scale,highest=True):
    y=np.linspace(*span,201)/scale+nose[1]
    pts=np.array([anterior(q,k) for k in y])
    return pts[np.argmax(pts[:,2] if highest else -pts[:,2])]
def length(x):
    return '—' if x is None else f'{x:.2f}'
def generate(side,writer,trace):
    eyeid='L' if side>0 else 'R'
    board=Image.new('RGB',(2060,1510),bg);d=ImageDraw.Draw(board)
    label(d,30,18,'芽   /   眼球安装位置     '+('左眼' if side>0 else '右眼')+'    ·    正交侧位    前方 ←',34)
    label(d,30,77,'C   球心       A   眼表前极       B   眉弓表面       N   鼻梁凹点       M   面颊表面       灰色侧影为表面投影',22,muted)
    for index,name in enumerate(['D87','V13','V14.46','V14.48']):
        legacy=index<2
        if legacy:
            data=np.load(assets/(name+'.npz'))
            def obj(i):return data[f'v{i}_0'].astype(float),data[f'f{i}']
            head=obj(22 if index==0 else 3)
            eye=obj((3 if side>0 else 1) if index==0 else (2 if side>0 else 1))
            e=eye[0]
        else:
            v=(old if index==2 else frames[::2])[0]
            head=(v,F[skin]);eye=(v,F[globe])
            e=v[g['eye_exteriors']&(v[:,0]*side>0)]
        a=head[0][np.unique(head[1])]
        nose=a[a[:,2].argmax()]
        unit='mm' if legacy else 'u'
        scale=100/(a[:,1].max()-nose[1])
        mm=1 if legacy else height*scale/100
        A=e[e[:,2].argmax()]
        C=R=None
        if index:
            fit=json.loads((assets/(('V13' if index==1 else 'V46')+eyeid+'.json')).read_text())
            C=np.array(fit['estimated_center_world']);R=fit['scleral_radius']
        axis=A if C is None else C
        slice0=cross(*head,axis[0])
        bridge=cross(*head,.001)
        pts=dict(B=anchor(slice0,(26,38),nose,scale),N=anchor(bridge,(12,25),nose,scale,False),M=anchor(slice0,(-6,9),nose,scale),A=A,T=nose)
        for key,p in pts.items():
            writer.writerow([name,eyeid,unit,mm,key,*(p-nose),*(C-nose if index else ['']*3),R,
                C[2]-p[2] if index else '',C[1]-p[1] if index else '',
                (C[2]-p[2])*scale if index else '',(C[1]-p[1])*scale if index else '',
                (A[2]-p[2])*scale,(A[1]-p[1])*scale])
        x0=24+1016*(index%2);y0=133+656*(index//2)
        im=profile(head,nose,scale,side)
        p=(eye[0]-nose)*scale
        ef=eye[1][np.all(side*eye[0][eye[1],0]>0,axis=1)]
        z=depth(np.c_[48-p[:,2]*3.36,353-p[:,1]*3.36,side*p[:,0]],ef)
        dy,dx=np.gradient(np.where(np.isfinite(z),z*3.36,0))
        light=np.clip((.75+.42*dx+.49*dy)/np.sqrt(1+dx*dx+dy*dy),0,1)
        tint=np.array([109,194,255])*(.44+.56*light[:,:,None])
        im=Image.fromarray(np.where(np.isfinite(z[:,:,None]),.36*np.asarray(im)+.64*tint,np.asarray(im)).astype('uint8'))
        pen=ImageDraw.Draw(im)
        def xy(p):return (round(48-(p[2]-nose[2])*scale*3.36),round(353-(p[1]-nose[1])*scale*3.36))
        for cutset,col in [(bridge,'#8c9cb0'),(slice0,'#cbd6e1'),(cross(*eye,axis[0]),blue)]:
            for p,q in cutset:pen.line([xy(p),xy(q)],col,2 if col==blue else 1)
        if index:
            cx,cy=xy(C)
            dash(pen,(0,cy),(w,cy),gold);dash(pen,(cx,0),(cx,h),gold)
            pen.line([xy(C),xy(C+[0,R,0])],gold,2)
            pen.ellipse((cx-4,cy-4,cx+4,cy+4),gold)
            label(pen,cx+9,cy+1,'C',20,gold)
        for key,(lx,ly) in dict(B=(208,163),M=(192,380),A=(22,236),N=(13,312)).items():
            x,y=xy(pts[key]);color=blue if key=='A' else fg
            pen.line([(x,y),(lx+6,ly+12)],color,1)
            pen.ellipse((x-3,y-3,x+3,y+3),color)
            pen.rectangle((lx-2,ly-2,lx+23,ly+25),panel)
            label(pen,lx,ly,key,18,color)
        # 50 mm ruler in original legacy scene units or D87-equivalent reference scaling.
        for i in range(51):
            px=round(372+i*scale*3.36/mm)
            pen.line([(px,506),(px,506-(12 if i%10==0 else 5))],fg)
            if i%10==0:label(pen,px-7,511,str(i),13)
        label(pen,366,464,'mm' if legacy else 'D87 等效 mm',16,muted)
        label(d,x0,y0,name+'     /     '+('源场景 mm' if legacy else '原始模型单位 u'),24)
        board.paste(im,(x0,y0+48))
        left=x0+575
        label(d,left,y0+61,'半径 R       '+length(R)+'   '+unit,22,blue)
        label(d,left,y0+108,'轴向前突    '+length(A[2]-C[2]-R if index else None)+'   '+unit,22,blue)
        label(d,left,y0+159,'球心减锚点       前后          上下',20,muted)
        for j,(k,title) in enumerate([('B','眉弓'),('N','鼻梁'),('M','面颊'),('A','前极')]):
            p=pts[k];y=y0+204+41*j
            label(d,left,y,k+'   '+title,19)
            for m0,ax in enumerate([2,1]):label(d,left+158+125*m0,y,f'{C[ax]-p[ax]:+.2f}' if index else '—',20)
        label(d,left,y0+388,'厚度   上睑 / 下睑    '+('环距中位数' if index==1 else '法线' if index else '缺内壁'),19,muted)
        for t in range(3):
            th=[None,None]
            if index==1:
                q=v13[f'v3_{t}']
                for j in range(2):
                    row=(2 if side>0 else 0)+j
                    u,l=[q[pairs['ix'][pairs[k][row,23:55]]] for k in ['outer','inner']]
                    th[j]=np.median(np.linalg.norm(u-l,axis=1))
            if index>1:
                q=(old if index==2 else frames[::2])[t]
                _,rings,_=list(strips(root))[int(side<0)]
                for j,(s,k,col) in enumerate([(1,4,9),(-1,6,8)]):
                    hit=probe(q,rings,s,col,k)
                    if hit:th[j]=hit[2]
            label(d,left,y0+430+41*t,['睁眼','半闭','闭眼'][t]+'     '+length(th[0])+'   /   '+length(th[1])+'   '+unit,20)
            trace.writerow([name,eyeid,t,unit,*th])
        label(d,left,y0+561,'后球面缺失，不作球拟合' if index==0 else ('头高等效  1 u ≈ %.4f mm'%mm if not legacy else '比例由源场景读取'),18,muted)
    label(d,26,1456,'正值为向前或向上。V14 刻度仅按 D87 鼻尖至头顶高换算，未经实物校准。前突为前极至球心的前向差减半径。',21,muted)
    board.save(out/('engineering'+eyeid+'.png'))
with (out/'landmarks.csv').open('w',newline='') as f,(out/'thickness.csv').open('w',newline='') as t:
    w1=csv.writer(f);w2=csv.writer(t)
    w1.writerow('build side unit ref_mm_per_unit landmark x y z cx cy cz R center_front center_up normalized_center_front normalized_center_up normalized_apex_front normalized_apex_up'.split())
    w2.writerow('build side phase_index unit upper lower'.split())
    for s in [1,-1]:generate(s,w1,w2)
