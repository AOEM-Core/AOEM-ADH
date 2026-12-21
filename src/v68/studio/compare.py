from pathlib import Path
import sys
ref,dest=map(Path,sys.argv[1:3])
assert ref.is_file()
(dest/'compare.html').write_text('''<!doctype html><meta charset="utf-8"><title>YA · 68</title>
<style>body{background:#181d28;color:#eff3ff;font:16px system-ui;margin:20px auto;max-width:1536px}
header{display:flex;align-items:center;gap:16px;padding:0 16px 14px}button{padding:8px 15px;border:0;background:#d1dcff;border-radius:6px}
#sheet{position:relative;width:100%;aspect-ratio:1.5}img{width:100%;position:absolute}input{flex:1}p{padding:0 16px}</style>
<header><b>YA · V14.68</b><button onclick="setMix(0)">参考图</button><input type=range min=0 max=100 value=100 oninput="setMix(this.value)" id=mix><button onclick="setMix(100)">模型</button><output id=read>100%</output></header>
<div id=sheet><img src="''' +ref.resolve().as_uri()+'''"><img id=model src="six.png"></div>
<p>拖动滑块叠加。空格切换。六格同画幅，机位未做逐像素配准。橙线和青线均为真实网格边。</p>
<script>function setMix(n){mix.value=n;model.style.opacity=n/100;read.value=n+'%'}
onkeydown=e=>{if(e.code==='Space'){e.preventDefault();setMix(mix.value>50?0:100)}}</script>''',encoding='utf-8')
