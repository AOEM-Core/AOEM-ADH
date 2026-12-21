"""Build local mesh overlays for orbital review. No image synthesis."""
from pathlib import Path
import numpy as np,sys,json
from aperture import depth
from scipy.spatial import ConvexHull

def study(root,folder,photos,marks):
    n=15551
    poses=np.fromfile(root/'dense.raw','<f4').reshape(3,101,n,3)
    m=np.fromfile(root/'regions.bin','u1',offset=32)
    f=np.load(root/'fit.npz')['faces']
    skin,eye=[f[((m[f]&bit)>0).all(1)] for bit in (1,6)]
    views=json.loads((root/'views.json').read_text())['views']
    obs=json.loads(marks.read_text())
    html=['''<!doctype html><meta charset="utf-8"><title>45 · 眼球定位</title><style>
body{max-width:1300px;margin:32px auto;padding:0 20px;background:#15171e;color:#eef1fa;font:16px/1.6 "Microsoft YaHei"}section{display:grid;grid-template-columns:1fr 1fr;gap:16px}article{background:#242631;padding:14px;border-radius:16px}svg,img{width:100%;border-radius:9px;display:block}button{border:none;border-radius:8px;background:#3c4b82;color:white;padding:10px 20px}.off g{display:none}a{color:#aabeff}</style>
<h2>眼球定位　·　V09B 与模型投影</h2>
<p>蓝色轮廓来自眼球网格，白十字为后部球面拟合中心。橙色标记是照片人工观察值，正面标在瞳孔中心，侧面标在可见前缘。二者不应重合。照片不提供球心深度真值。</p>
<button onclick="document.body.classList.toggle('off')">显示或隐藏标记</button><section>''']
    v=poses[0,0].astype(float)
    for key in ('07_02','07_04','07_06','07_01'):
        x,y,s,yaw=views[key]['camera']
        c,d=np.cos(np.deg2rad(yaw)),np.sin(np.deg2rad(yaw))
        P=np.array([[c,0,d],[0,-1,0]])*s/90
        uri=next(photos.glob(key+'*.png')).resolve().as_uri()
        cx=x-22*d
        html.append(f'<article>{key}<svg viewBox="{cx-84} {y-50} 168 100"><image href="{uri}" width="504" height="504"/><g>')
        for sign,name in [(1,'left'),(-1,'right')]:
            if sign*d>.9:continue
            u=v[((m&6)>0)&(sign*v[:,0]>0)]
            t=u[u[:,2]<=u[:,2].mean()+3]
            center=np.linalg.lstsq(np.c_[2*t,np.ones(len(t))],np.sum(t*t,axis=1),rcond=None)[0][:3]
            a,b=P@center+[x,y]
            pts=u@P.T+[x,y]
            path=' '.join(f'{i:.3f},{j:.3f}' for i,j in pts[ConvexHull(pts).vertices])
            html.append(f'<polygon points="{path}" fill="#5577ee" fill-opacity=".16" stroke="#324acf" stroke-width=".45"/><path d="M{a-3} {b}h6M{a} {b-3}v6" stroke="white" stroke-width=".6"/>')
            ox,oy=obs[name][key]
            html.append(f'<circle cx="{ox}" cy="{oy or y}" r="1.6" stroke="#fe8725" fill="none" stroke-width=".6"/>')
        html.append('</g></svg></article>')
    html.append('</section><h2>眨眼　·　白模与深度检测</h2><p>每行左侧为原生视口，右侧蓝色区域为眼球深度在皮肤之前的采样点。闭合时残留的蓝点需要排查；未着色的区域不能据此认定为泪阜。</p>')
    for k in (0,50,100):
        v=poses[0,k]
        vis=depth(v,eye,1,12)>depth(v,skin,1,12)
        rows=[]
        for y,line in enumerate(vis):
            for a,b in np.flatnonzero(np.diff(np.r_[False,line,False].astype(int))).reshape(-1,2):
                rows.append(f'M{a} {len(vis)-1-y}h{b-a}')
        path=''.join(rows)
        html.append(f'<h3>{k}%</h3><section><img src="studio/rim{k}/clay1.png"><article>画面右眼 · 投影面积 {vis.sum()/144:.3f} 模型单位²<svg viewBox="0 0 696 504"><path d="{path}" stroke="#84baff" stroke-width="1.1"/></svg></article></section>')
    (folder/'eyes.html').write_text(''.join(html),encoding='utf8')
if __name__=='__main__':study(*map(Path,sys.argv[1:]))
