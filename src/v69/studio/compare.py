"""Generate a private, offline six-view wireframe comparator.

Usage: python -B compare.py REFERENCE_PNG OUT
The reference stays in place. OUT/six.png and OUT/compare.html belong together.
"""
import argparse
from html import escape
from pathlib import Path
import re
import struct


def png_size(path):
    with path.open("rb") as stream:
        header = stream.read(24)
    if len(header) != 24 or header[:8] != b"\x89PNG\r\n\x1a\n" or header[12:16] != b"IHDR":
        raise ValueError(f"Expected a PNG image: {path}")
    width, height = struct.unpack(">II", header[16:])
    if width < 3 or height < 2:
        raise ValueError(f"Invalid turnaround sheet: {path}")
    return width, height


def version_name(folder):
    for part in reversed(folder.resolve().parts):
        found = re.fullmatch(r"v(?:14[._-])?(\d+[a-z]?)", part, re.I)
        if found:
            return "V14." + found.group(1).upper()
    return folder.name


def generate(reference, out, label=None):
    rw, rh = png_size(reference)
    mw, mh = png_size(out / "six.png")
    page = HTML.replace("{{VERSION}}", escape(label or version_name(out)))
    page = page.replace("{{REF}}", escape(reference.resolve().as_uri(), quote=True))
    page = page.replace("{{DIMS}}", f"{rw} × {rh} / {mw} × {mh}")
    target = out / "compare.html"
    target.write_text(page, encoding="utf-8")
    print(target)


HTML = r"""<!DOCTYPE html>
<html lang="zh-CN">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="referrer" content="no-referrer">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src 'self' file:; script-src 'unsafe-inline'; style-src 'unsafe-inline'">
<title>ASR Studio · {{VERSION}} 布线对照</title>
<style>
:root{color-scheme:dark;--fg:#edf0fb;--muted:#adb6cb;--line:#353b4d;--accent:#c2d3ff}
*{box-sizing:border-box}
body{margin:0;background:#11131a;color:var(--fg);font:14px/1.55 "Segoe UI","Microsoft YaHei UI",sans-serif;font-variant-numeric:tabular-nums}
main{max-width:2120px;margin:auto;padding:16px clamp(14px,2vw,42px)}
header,nav,.line,.controls,.group,footer{display:flex;align-items:center;flex-wrap:wrap;gap:8px}
header{justify-content:space-between;padding-bottom:14px;border-bottom:1px solid var(--line)}
h1{margin:0;font-size:19px;letter-spacing:.01em}
strong{color:var(--accent);font-weight:600}
small,footer,.muted{color:var(--muted);font-size:13px}
button{background:#252936;color:var(--fg);border:1px solid transparent;border-radius:7px;padding:7px 13px;font:inherit;cursor:pointer}
button:hover{background:#363d52}
button[aria-pressed=true]{background:var(--accent);color:#111728}
button:focus-visible,input:focus-visible{outline:2px solid #91bcff;outline-offset:2px}
button:disabled{opacity:.44;cursor:default}
nav{justify-content:space-between;padding:12px 0}
#views button{background:none;color:#bcc6de;padding:6px 10px}
#views button:hover,#views button[aria-pressed=true]{background:#323a51;color:white}
#stage{display:flex;justify-content:center;gap:12px;min-height:150px}
figure{margin:0;min-width:0;flex:1;display:flex;flex-direction:column;align-items:center}
canvas{display:block;touch-action:none;border-radius:8px;max-width:100%;cursor:grab;background:#1c202b}
canvas:active{cursor:grabbing}
figcaption{padding:0 0 6px;font-size:13px;color:#d4dbef}
[hidden]{display:none!important}
.controls{justify-content:space-between;border:1px solid var(--line);border-radius:10px;background:#1b1f2a;padding:11px 14px;margin-top:15px}
label{display:inline-flex;align-items:center;gap:7px;color:#c5cde3;white-space:nowrap}
input{accent-color:#b4caff}
input[type=number]{padding:5px 6px;width:82px;border:1px solid #424a60;background:#111520;color:var(--fg);border-radius:5px;font:inherit}
input[type=range]{width:clamp(98px,12vw,240px)}
footer{padding-top:12px;justify-content:space-between}
#err{color:#ffc783}
kbd{font:12px ui-monospace,monospace;border:1px solid #48516b;border-radius:4px;padding:1px 5px}
@media(max-width:740px){button{padding:6px 8px}.controls{gap:10px}#stage{gap:5px}input[type=number]{width:70px}}
</style>
<main>
<header>
<h1>ASR Studio　<strong>{{VERSION}}</strong>　布线对照</h1>
<div class="group" id="modes">
<button data-mode="ref">参考图</button><button data-mode="model">模型</button>
<button data-mode="mix">叠加</button><button data-mode="pair">左右并排</button>
<button id="flip" title="空格切换">⇄  切换</button>
</div>
</header>
<nav>
<div class="group" id="views">
<button data-cell="-1">六视图</button><button data-cell="0">左斜</button>
<button data-cell="1">正面</button><button data-cell="2">右斜</button>
<button data-cell="3">左侧</button><button data-cell="4">背面</button>
<button data-cell="5">右侧</button><button id="eyes">眼部放大</button>
</div>
<label>模型不透明度 <input type="range" id="opacity" min="0" max="100" value="50"><output id="alpha">50%</output></label>
</nav>
<div id="err" role="status">正在读取本地六视图…</div>
<div id="stage">
<figure><figcaption id="labelA"></figcaption><canvas id="a" aria-label="主对照画面"></canvas></figure>
<figure id="right"><figcaption id="labelB"></figcaption><canvas id="b" aria-label="模型画面"></canvas></figure>
</div>
<section class="controls" aria-label="逐视角手动配准">
<div class="group"><strong id="which"></strong><span class="muted">手动配准</span></div>
<div class="group">
<label>X <input id="x" type="number" min="-300" max="300" step="0.5">px</label>
<label>Y <input id="y" type="number" min="-300" max="300" step="0.5">px</label>
<label>比例 <input id="scale" type="number" min="50" max="200" step="0.5">%</label>
<label>旋转 <input id="angle" type="number" min="-30" max="30" step="0.1">°</label>
</div>
<div class="group"><button id="zero">重置本格</button><button id="all">全部重置</button></div>
</section>
<footer>
<div>拖动模型配准　双击单格放大　<kbd>空格</kbd> 切换　<kbd>← ↑ ↓ →</kbd> 微调　<kbd>E</kbd> 眼部　<kbd>Esc</kbd> 总览</div>
<small>参考 / 模型　{{DIMS}}</small>
</footer>
<footer>每格独立调整。位移以参考图原始像素计，向右、向下为正。配准仅用于查看，刷新后复原，不修改网格。</footer>
</main>
<img hidden id="ref" src="{{REF}}" alt="">
<img hidden id="mesh" src="six.png" alt="">
<script>
"use strict";
const $=id=>document.getElementById(id);
const names=["左斜","正面","右斜","左侧","背面","右侧"];
const fresh=()=>({x:0,y:0,scale:100,angle:0});
let reg=names.map(fresh),cell=-1,active=1,eyes=false,mode="pair",ready=false,drag=null;
const fields=Object.keys(fresh());
const sheets=[$("ref"),$("mesh")];
const canvases=[$("a"),$("b")];
const label={ref:"参考图",model:document.querySelector("h1 strong").textContent+" 模型",mix:"参考图 + 模型"};
const boxes=[[.135,.328,.49,.32],[.225,.336,.55,.32],[.375,.328,.49,.32],
             [.09,.328,.39,.32],null,[.52,.328,.39,.32]];
function crop(){return eyes?boxes[cell]:[0,0,1,1]}
function setFields(){
    $("which").textContent=names[active];
    for(const key of fields)$(key).value=Number(reg[active][key].toFixed(2));
}
function paintLayer(ctx,source,index,adjusted,blend){
    const sw=source.naturalWidth/3,sh=source.naturalHeight/2;
    const sx=index%3*sw,sy=Math.floor(index/3)*sh;
    ctx.save();
    if(adjusted){
        const t=reg[index];
        ctx.translate(.5+t.x/(sheets[0].naturalWidth/3),.5+t.y/(sheets[0].naturalHeight/2));
        ctx.rotate(t.angle*Math.PI/180);
        ctx.scale(t.scale/100,t.scale/100);
        ctx.translate(-.5,-.5);
        ctx.globalAlpha=blend;
    }
    ctx.drawImage(source,sx,sy,sw,sh,0,0,1,1);
    ctx.restore();
}
function draw(canvas,kind){
    const ctx=canvas.getContext("2d");
    const [x,y,w,h]=crop();
    const cw=canvas.width/(cell<0?3:1),ch=canvas.height/(cell<0?2:1);
    ctx.fillStyle="#292f42";ctx.fillRect(0,0,canvas.width,canvas.height);
    for(let i=0;i<6;i++){
        if(cell>=0&&i!==cell)continue;
        const left=cell<0?(i%3)*cw:0,top=cell<0?Math.floor(i/3)*ch:0;
        ctx.save();
        ctx.translate(left,top);ctx.beginPath();ctx.rect(0,0,cw,ch);ctx.clip();
        ctx.scale(cw/w,ch/h);ctx.translate(-x,-y);
        if(kind!=="model")paintLayer(ctx,sheets[0],i,false,1);
        if(kind!=="ref")paintLayer(ctx,sheets[1],i,true,kind==="mix"?Number($("opacity").value)/100:1);
        ctx.restore();
        if(cell<0){
            ctx.lineWidth=i===active?3:1;
            ctx.strokeStyle=i===active?"#7596f2":"#798297";
            ctx.strokeRect(left+1,top+1,cw-2,ch-2);
        }
    }
}
function paint(){
    if(!ready)return;
    draw(canvases[0],mode==="pair"?"ref":mode);
    if(mode==="pair")draw(canvases[1],"model");
}
function layout(){
    $("right").hidden=mode!=="pair";
    $("labelA").textContent=label[mode==="pair"?"ref":mode];
    $("labelB").textContent=label.model;
    $("alpha").textContent=$("opacity").value+"%";
    $("eyes").disabled=cell===4;
    $("eyes").setAttribute("aria-pressed",eyes);
    for(const btn of document.querySelectorAll("[data-cell]"))btn.setAttribute("aria-pressed",Number(btn.dataset.cell)===cell);
    for(const btn of document.querySelectorAll("[data-mode]"))btn.setAttribute("aria-pressed",btn.dataset.mode===mode);
    setFields();
    if(!ready)return;
    const ar=sheets[0].naturalWidth/sheets[0].naturalHeight;
    const ratio=cell<0?ar:ar*2/3*crop()[2]/crop()[3];
    const maxWidth=canvases[0].parentElement.clientWidth;
    const width=Math.min(maxWidth,Math.max(280,innerHeight-294)*ratio);
    const dpr=Math.min(3,window.devicePixelRatio||1);
    for(const c of canvases){
        c.style.width=width+"px";c.style.height=width/ratio+"px";
        c.width=Math.round(width*dpr);c.height=Math.round(width/ratio*dpr);
    }
    paint();
}
function visit(i){
    if(i>=0)active=i;
    cell=i;
    if(i===4||i===-1)eyes=false;
    layout();
}
function zoomEyes(){
    if(cell===4)return;
    if(cell<0){if(active===4)active=1;cell=active}
    eyes=!eyes;layout();
}
function switchSide(){mode=mode==="model"?"ref":"model";layout()}
function hit(event){
    if(cell>=0)return cell;
    const r=event.currentTarget.getBoundingClientRect();
    return Math.max(0,Math.min(2,Math.floor(3*(event.clientX-r.left)/r.width)))+
           3*Math.max(0,Math.min(1,Math.floor(2*(event.clientY-r.top)/r.height)));
}
function clamp(key,n){return Math.min(Number($(key).max),Math.max(Number($(key).min),n))}
for(const c of canvases){
    c.ondblclick=e=>visit(cell<0?hit(e):-1);
    c.onpointerdown=e=>{
        if(e.button!==0||!ready)return;
        active=hit(e);setFields();paint();
        if(mode==="ref"||(mode==="pair"&&c===canvases[0]))return;
        c.setPointerCapture(e.pointerId);
        const r=c.getBoundingClientRect();
        drag={id:e.pointerId,ox:e.clientX,oy:e.clientY,t:{...reg[active]},
              dx:sheets[0].naturalWidth*crop()[2]/r.width/(cell<0?1:3),
              dy:sheets[0].naturalHeight*crop()[3]/r.height/(cell<0?1:2)};
    };
    c.onpointermove=e=>{
        if(!drag||drag.id!==e.pointerId)return;
        reg[active].x=clamp("x",drag.t.x+(e.clientX-drag.ox)*drag.dx);
        reg[active].y=clamp("y",drag.t.y+(e.clientY-drag.oy)*drag.dy);
        setFields();paint();
    };
    c.onpointerup=c.onpointercancel=c.onlostpointercapture=()=>{drag=null};
}
for(const btn of document.querySelectorAll("[data-cell]"))btn.onclick=()=>visit(Number(btn.dataset.cell));
for(const btn of document.querySelectorAll("[data-mode]"))btn.onclick=()=>{mode=btn.dataset.mode;layout()};
for(const key of fields){
    $(key).oninput=()=>{
        const n=$(key).valueAsNumber;
        if(Number.isFinite(n)){reg[active][key]=clamp(key,n);paint()}
    };
    $(key).onchange=setFields;
}
$("eyes").onclick=zoomEyes;
$("flip").onclick=switchSide;
$("opacity").oninput=()=>{mode="mix";layout()};
$("zero").onclick=()=>{reg[active]=fresh();setFields();paint()};
$("all").onclick=()=>{reg=names.map(fresh);setFields();paint()};
window.onresize=layout;
window.onkeydown=e=>{
    if(e.target.tagName==="INPUT"||e.ctrlKey||e.metaKey||e.altKey)return;
    if(e.code==="Space"){e.preventDefault();switchSide()}
    if(e.code==="KeyE")zoomEyes();
    if(e.code==="Escape")visit(-1);
    const dir={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[e.key];
    if(dir){
        e.preventDefault();const d=e.shiftKey?5:1;
        reg[active].x=clamp("x",reg[active].x+d*dir[0]);
        reg[active].y=clamp("y",reg[active].y+d*dir[1]);
        setFields();paint();
    }
};
layout();
Promise.all(sheets.map(s=>s.decode())).then(()=>{
    ready=true;$("err").hidden=true;layout();
}).catch(()=>{$("err").textContent="图片加载失败。请确认本地参考图和同目录下的 six.png 均可访问。"});
</script>
</html>"""


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("reference_png", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument('--label')
    args = cli.parse_args()
    generate(args.reference_png, args.out, args.label)
