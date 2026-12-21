"""Draw visible globe samples over paired, unmodified native lid captures."""
from aperture import depth
from pathlib import Path
import sys,numpy as np
from itertools import groupby
def draw(app,pitch,rate=16):
    m=np.fromfile(app/'regions.bin','u1',offset=32)
    f=np.load(app/'fit.npz')['faces']
    skin,eye=[f[((m[f]&bit)>0).all(1)] for bit in (1,6)]
    v=np.fromfile(app/'contacts.raw','<f4').reshape(26,2,len(m),3)[1,1].astype(float)
    t=np.deg2rad(pitch)
    a,b=np.cos(t),np.sin(t)
    v[:,1:]=(v[:,1:]+[7,0])@np.array([[a,b],[-b,a]])
    mask=depth(v,eye,1,rate)>depth(v,skin,1,rate)
    s=900/410*7
    d=[]
    for i in np.flatnonzero(mask.any(1)):
        row=np.flatnonzero(mask[i])
        for run in np.split(row,np.flatnonzero(np.diff(row)>1)+1):
            d.append(f'M{620+(run[0]/rate-24)*s:.2f} {450-(i/rate-20)*s:.2f}h{len(run)*s/rate:.2f}')
    print(app.name,pitch,'area',mask.sum()/rate**2)
    return ''.join(d),mask.sum()/rate**2

if __name__=='__main__':
    folder=Path(sys.argv[1])
    page="""<!doctype html><meta charset=utf-8><title>ASR Studio | Lid</title>
<style>body{background:#16171c;color:#e7e9f2;font:16px system-ui;margin:3%}svg{width:100%;background:#232429}section{display:grid;grid-template-columns:1fr 1fr;gap:14px}input:not(:checked)~section path{display:none}h2{font-size:16px}</style>
<h1>ASR Studio · 眨眼检查</h1><input id=toggle type=checkbox checked><label for=toggle>显示橙色眼球外露采样线</label><p>同一侧眼睛，面积按模型单位平方计。每单位 16 × 16 采样。接近零仍可能有细缝。</p><section>"""
    for n,pitch in enumerate([0,-20,20],1):
        for name,label,argv in [('lidOld','修正前',2),('lidNew','修正后',3)]:
            if len(sys.argv)<=argv:continue
            d,area=draw(Path(sys.argv[argv]),pitch)
            page+=f'<article><h2>{label}　{pitch}°　{area:.3f}</h2><svg viewBox="0 240 1240 420"><image href="studio/{name}/clay{n}.png" width="1240" height="900"/><path d="{d}" stroke="#ff803d" stroke-width="2.2"/></svg></article>'
    (folder/('lids.html' if len(sys.argv)>3 else 'before.html')).write_text(page+'</section>',encoding='utf8')
