from pathlib import Path
import sys,numpy as np
from brow_fit import samples
old,folder,csvfile,photos=map(Path,sys.argv[1:])
fit=np.load(old/'fit.npz')
v=fit['after']
pages=['''<!doctype html><meta charset="utf-8"><title>14.44 · 眉眼审阅</title>
<style>body{margin:auto;max-width:1280px;background:#171820;color:#ececf4;font:16px/1.6 "Microsoft YaHei"}section{display:grid;grid-template-columns:1fr 1fr;gap:10px}svg,img{width:100%;border-radius:12px}button{background:#384369;color:white;border:none;border-radius:8px;padding:10px 20px}.off g{display:none}article{background:#252733;border-radius:14px;padding:12px}</style>
<h2>眉弓与上眼睑　·　V14.44</h2><button onclick="document.body.classList.toggle('off')">开关辅助线</button>
<p>先看白模。紫线沿上眼睑暗沟，蓝线标示眼裂，虚线圈出需要检查的转折。线条为人工读图标注，不能当作解剖边界。</p><section>''']
for i,path,ellipse in [(4,'M510 452 Q545 484 605 504 M601 466 Q712 511 760 574','545 478 62 38'),(2,'M463 530 Q484 448 548 448 M684 460 Q830 478 938 566','493 502 65 75')]:
    x,y,rx,ry=ellipse.split()
    rim='M608 505 Q648 545 713 594 Q686 644 617 676' if i==4 else 'M475 650 Q539 497 608 502 Q716 501 851 589 Q815 664 600 679'
    pages.append(f'<article>V14.43　原生白模<svg viewBox="0 0 1240 900"><image href="studio/old/clay{i}.png" width="1240" height="900"/><g fill="none" stroke-width="3"><path d="{path}" stroke="#a670ff"/><path d="{rim}" stroke="#2772e0"/><ellipse cx="{x}" cy="{y}" rx="{rx}" ry="{ry}" stroke="#ffd28a" stroke-dasharray="9 6"/></g></svg></article>')
pages.append('</section><p>V09B 局部放大。同侧眼周对齐，蓝点为 GLR 观测，橙点为旧模型，紫圈为新模型。水平线只显示深度拟合关注的横向差异。眉毛位置不能直接证明骨骼深度。</p><section>')
new=folder/'studio/app/fit.npz'
for key,ids,d,a,uv in samples(old/'app',csvfile,v):
    uri=next(photos.glob(key+'*.png')).resolve().as_uri()
    x,y=uv.mean(0)-[60,44]
    pages.append(f'<article>{key}<svg viewBox="{x} {y} 120 88"><image href="{uri}" width="504" height="504"/><g>')
    for i,(u,w),(s,t) in zip(ids,a,uv):
        pages.append(f'<path d="M{u} {w}H{s}V{t}" fill="none" stroke="white" stroke-width=".25"/><circle cx="{s}" cy="{t}" r=".7" fill="#125eff"/><circle cx="{u}" cy="{w}" r=".7" fill="#ff8e21"/>')
        if new.exists():
            z=u+d*(np.load(new)['after'][i,2]-v[i,2])
            pages.append(f'<circle cx="{z}" cy="{w}" r="1" fill="none" stroke="#9438ef" stroke-width=".35"/>')
    pages.append('</g></svg></article>')
pages.append('</section>')
if new.exists():
    import json
    cuts=json.loads((folder/'slices.json').read_text())
    pages.append('''<h2>眼球包裹　·　沿双眼中心切开</h2><p>拖动查看 11 个原生接触采样。蓝色为眼球，白色为皮肤，标注为截面开口的模型单位。左右按画面排序。单一截面不能证明整条眼裂完全闭合。</p><input type="range" min="0" max="10" value="5" style="width:70%" oninput="pick(this.value)">　<span id="stamp"></span>''')
    for index,sides in enumerate(cuts[:11]):
        pages.append(f'<section class="frame" style="display:{"grid" if index==5 else "none"}">')
        for side in sides:
            pages.append(f'<article>开口 {side["opening"]:.3f}<svg viewBox="-27 -31 62 62">')
            for k,color in [('eye','#8dacee'),('skin','#f4f4f9')]:
                path=''.join(f'M{-z} {-y}L{-w} {-h}' for (y,z),(h,w) in side[k])
                pages.append(f'<path d="{path}" fill="none" stroke="{color}" stroke-width=".18"/>')
            pages.append('</svg></article>')
        pages.append('</section>')
    pages.append('''<script>function pick(k){document.querySelectorAll(".frame").forEach((el,i)=>el.style.display=i===Number(k)?"grid":"none");document.getElementById("stamp").textContent="眨眼 "+k*10+"%"}pick(5)</script><h2>闭眼侧面　·　检查内侧折痕</h2><section><img src="studio/shut/clay4.png"><img src="studio/shut/clay5.png"></section>''')
    pages.append('<h2>同机位对照　·　左旧右新</h2><section>')
    for i in [1,2,3,4,5,6]:
        for name in ['old','new']:pages.append(f'<img loading="lazy" src="studio/{name}/clay{i}.png">')
    pages.append('</section>')
(folder/'brow.html').write_text(''.join(pages),encoding='utf8')
