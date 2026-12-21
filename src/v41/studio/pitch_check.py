"""Paired pitch sweep with the same fixed window for each eye and pose."""
from pathlib import Path
from aperture import depth
import numpy as np, sys

def project(app,rate):
    m=np.fromfile(app/'regions.bin','u1',offset=32)
    f=np.load(app/'fit.npz')['faces']
    seq=np.fromfile(app/'contacts.raw','<f4').reshape(26,2,len(m),3)[:,1]
    groups=[f[((m[f]&bit)>0).all(1)] for bit in (1,6)]
    result=[]
    for pitch in range(-30,31,5):
        t=np.radians(pitch)
        c,s=np.cos(t),np.sin(t)
        row=[]
        for j in (1,11,24):
            v=seq[j].astype(float)
            v[:,1:]=(v[:,1:]+[7,0])@np.array([[c,s],[-s,c]])
            skin,eye=[depth(v,faces,1,rate,-90,180) for faces in groups]
            row.append(np.count_nonzero(eye>skin)/rate**2)
        result.append(row)
    return np.array(result)

if __name__=='__main__':
    a,b=[project(Path(p),8) for p in sys.argv[1:3]]
    if len(sys.argv)>3:
        write_report=Path(sys.argv[3])
        html="""<!doctype html><meta charset=utf-8><title>ASR Studio | Pitch</title><style>
body{background:#191b20;color:#fafafa;margin:4%;font:16px system-ui}section{display:grid;grid-template-columns:repeat(3,1fr);gap:20px}article{background:#242730;padding:18px;border-radius:12px}a{color:#adcaff}div{display:grid;grid-template-columns:42px 1fr 110px;align-items:center;margin:12px 0;font-variant-numeric:tabular-nums}i{display:block;height:6px;margin:3px 0;border-radius:3px}small{text-align:right}@media(max-width:1000px){section{grid-template-columns:1fr}}</style>
<a href="lids.html">查看单眼白模与采样线 ↗</a><h1>闭眼时的双眼外露面积</h1>
<p>模型单位平方 · 数值越小越好 · 每单位 8 × 8 采样　<span style="color:#ffac75">修正前</span> → <span style="color:#9cc2ff">修正后</span></p><section>"""
        for k,title in enumerate(['眨眼','合眼','下视眨眼']):
            html+=f'<article><h2>{title}</h2>'
            scale=100/max(a[:,k].max(),b[:,k].max(),1e-9)
            for i,angle in enumerate(range(-30,31,5)):
                x,y=a[i,k],b[i,k]
                html+=f'<div>{angle}°<span><i style="background:#ffac75;width:{x*scale}%"></i><i style="background:#9cc2ff;width:{y*scale}%"></i></span><small>{x:.2f} → {y:.2f}</small></div>'
            html+=f'<p>平均　{a[:,k].mean():.3f} → {b[:,k].mean():.3f}</p></article>'
        write_report.write_text(html+'</section>',encoding='utf8')
    for i,angle in enumerate(range(-30,31,5)):
        print(angle,a[i].round(3),b[i].round(3))
    print('mean',a.mean(0).round(3),b.mean(0).round(3))
    print('max',a.max(0).round(3),b.max(0).round(3))
