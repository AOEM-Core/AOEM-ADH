"""Measure and draw exact triangle intersections on matched sagittal cuts."""
from pathlib import Path
import sys
import numpy as np
from lid_slice import cut

def front(lines,y):
    a,b=lines.transpose(1,0,2)
    k=(a[:,0]<y)!=(b[:,0]<y)
    a,b=a[k],b[k]
    return np.max(a[:,1]+(y-a[:,0])*(b[:,1]-a[:,1])/(b[:,0]-a[:,0]),initial=-np.inf)

def notch(lines):
    y=np.arange(-14.,.01,.25)
    z=np.array([front(lines,t) for t in y])
    if np.min(z)<-25:return np.nan
    return float((np.linspace(z[0],z[-1],len(z))-z).max())

def diagram(v,skin,outer,x,socket):
    html=['<svg viewBox="-27 -30 80 60">']
    for f,color in [(socket,'#dd899b'),(outer,'#61b5ff'),(skin,'#ff646c')]:
        seg=cut(v,f,x)
        path=''.join(f'M{-z:.3f} {-y:.3f}L{-w:.3f} {-h:.3f}' for (y,z),(h,w) in seg if min(abs(z),abs(w))<55 and min(abs(y),abs(h))<35)
        dash='stroke-dasharray=".7 .9"' if color=="#dd899b" else ""
        html.append(f'<path {dash} d="{path}" stroke="{color}" fill="none" stroke-linecap="round" stroke-width=".38"/>')
    return ''.join(html)+'</svg>'

def run(old,new,out,mapping,source):
    m=np.fromfile(old/'regions.bin','u1',offset=32)
    f=np.load(old/'fit.npz')['faces']
    model=np.load(source)
    outer=dict(zip(model['vertex_group_names'],model['vertex_groups'][:,np.load(mapping)]>.5))['eye_exteriors']
    skin=f[(m[f]&1>0).all(1)]
    eye=f[outer[f].all(1)]
    g=dict(zip(model['vertex_group_names'],model['vertex_groups'][:,np.load(mapping)]>.5))
    socket=f[g['eye_sockets'][f].any(1)&~g['eyes'][f].any(1)&~((m[f]&1)>0).all(1)]
    assert len(eye)>100
    html=['''<!doctype html><meta charset="utf-8"><title>45 · 眼睑包裹</title>
<style>body{max-width:1300px;margin:28px auto;padding:0 20px;background:#15171e;color:#eef1fa;font:16px/1.6 "Microsoft YaHei"}section{display:grid;grid-template-columns:repeat(3,1fr);gap:12px}article{background:#23252f;padding:12px;border-radius:14px}svg,img{width:100%;border-radius:10px;display:block}button{border:none;border-radius:8px;background:#3c4b82;color:white;padding:10px 20px}a{color:#aabeff}</style>
<h2>眼睑如何包裹眼球</h2><p><b style="color:#ff646c">红线 · 眼周皮肤与睑缘</b>　　 <b style="color:#61b5ff">蓝线 · 眼球外表面</b>　　 <b style="color:#dd899b">粉红虚线 · 模板眼窝内层，仍与眼球相交</b>。鼻尖方向向左。每条线来自实际三角网格剖切，未用圆替代眼球。</p>
<p>固定横向坐标。侧面截图会重叠不同深度的组织，以下各列只看同一切面。红线包含可见皮肤和网格中的内折区域，不能据此确定真实组织厚度。</p>
<input type="range" min="0" max="10" value="0" oninput="pick(this.value)" style="width:60%">　<span id="pct"></span>　<button onclick="swap()">切换左右眼</button>　<a href="eyes.html">眼球定位</a>''']
    sheet=['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="674" viewBox="0 0 1200 674"><rect width="1200" height="674" fill="#15171e"/><g fill="white" font-family="Segoe UI,Arial" font-size="18"><text x="22" y="30">ASR STUDIO   /   CENTRAL SECTION</text><text x="510" y="30" fill="#ff646c">Lid surface</text><text x="680" y="30" fill="#61b5ff">Globe exterior</text><text x="895" y="30" fill="#dd899b">Socket lining</text></g>']
    for name,root in [('V14.44',old),('V14.45 试验',new)]:
        seq=np.fromfile(root/'sweep.raw','<f4').reshape(24,11,len(m),3)[0]
        for side in [1,-1]:
            for i,v in enumerate(seq):
                html.append(f'<div class="slice" data-key="{side}_{i}" style="display:none"><h3>{name}</h3><section>')
                for x,title in [(32.01,'内侧'),(45.01,'中央'),(59.01,'外侧')]:
                    html.append(f'<article>{title}　X = {side*x:.2f}'+diagram(v,skin,eye,side*x,socket)+'</article>')
                html.append('</section></div>')
            x=side*45.01
            sk=cut(seq[0],skin,x)
            ball=cut(seq[0],eye,x)
            tip=ball[:,:,1].max()
            print('section',name,side,'globe tip, upper at 12, lower at -13',np.round([tip,front(sk,12),front(sk,-13)],3))
            if side==1:
                for col,k in enumerate([0,5,10]):
                    title=('14.44' if root==old else '14.45')+'   /   '+str(k*10)+'%'
                    xx=12+col*398
                    yy=48+(0 if root==old else 310)
                    sheet.append(f'<rect x="{xx}" y="{yy}" width="384" height="300" rx="12" fill="#23252f"/><text x="{xx+18}" y="{yy+26}" font-family="Arial" font-size="16" fill="white">{title}</text>')
                    sheet.append(diagram(seq[k],skin,eye,x,socket).replace('<svg ',f'<svg x="{xx+12}" y="{yy+30}" width="360" height="270" overflow="hidden" '))
            scores=[notch(cut(seq[-1],skin,side*x)) for x in np.arange(32.01,60,.5)]
            print(name,side,'open sections',np.isnan(scores).sum(),'of',len(scores),'valley median p95 max',np.round(np.nanpercentile(scores,[50,95,100]),3))
    html.append('''<script>let side=1,k=10;function pick(v){k=v;document.querySelectorAll(".slice").forEach(el=>el.style.display=el.dataset.key===side+"_"+k?"block":"none");document.getElementById("pct").textContent=(side>0?"画面右眼":"画面左眼")+" · 闭眼 "+k*10+"%"}function swap(){side=-side;pick(k)}pick(0)</script><h3>同角度白模　·　旧版与试验版</h3><section style="grid-template-columns:1fr 1fr"><img src="../v44/studio/shut/clay4.png"><img src="studio/rim100/clay4.png"></section>''')
    out.with_suffix('.svg').write_text(''.join(sheet)+'</svg>',encoding='utf8')
    html.append('<h3>新白模侧面　·　睁眼、半闭、全闭</h3><section>'+''.join(f'<img src="studio/rim{k}/clay4.png">' for k in (0,50,100))+'</section>')
    out.write_text(''.join(html),encoding='utf8')
if __name__=='__main__':run(*map(Path,sys.argv[1:]))
