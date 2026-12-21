"""Local-only drawing review. Keep this file's output beside private app folders."""
import json,sys
from seam import scan
from lip_section import sections,read
from pathlib import Path
root=Path(sys.argv[1]).resolve()
refs=json.loads((root/'app/references.json').read_text(encoding='utf8'))
rows=[]
for f in refs:
    if f.get('key')!='03_04':continue
    n,label,x,y,s=f['study']
    urls=[f['url']]
    marks=[[]]
    geometry=[[]]
    for folder in ('lipOld','lipNew'):
        path=root/folder/f'clay{n}.png'
        assert path.is_file()
        urls.append(path.as_uri())
        app=root/'app' if folder=='lipNew' else root/'lipOld'
        k=f['span']/90
        geometry.append([[float(f['cx']+u*k),float(f['cy']-v*k)] for u,_,v,*rest in sections(*read(app))])
        marks.append([[x+i*s,y+j*s] for i,j in scan(path)] if f['key']=='03_04' else [])
    rows.append(dict(geometry=geometry,marks=marks,name=label,urls=urls,crop=[120,150,280,280],lines=f['guides'][3:],x=x,y=y,s=s))
assert rows
rows.sort(key=lambda item:item["s"])
page="""<!doctype html><html lang="zh"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>ASR Studio · 白模辅助线</title>
<style>
*{box-sizing:border-box}body{font:15px/1.6 'Segoe UI','Microsoft YaHei',sans-serif;margin:0 auto;padding:3vw;background:#13151b;color:#edf1fa;max-width:2020px}header,nav{display:flex;align-items:center;gap:10px;flex-wrap:wrap}header{justify-content:space-between;letter-spacing:2px;color:#b8c9ec}h1{font-size:26px;font-weight:550;margin:16px 0}nav{margin:14px 0}button,a{font:inherit;cursor:pointer;color:#c8d2e4;background:#1e222d;border:1px solid #373d4e;border-radius:9px;padding:7px 14px;text-decoration:none}button.on{background:#c5d9ff;color:#13203a}main,aside{display:grid;grid-template-columns:repeat(3,1fr);gap:14px}aside{grid-template-columns:repeat(4,1fr);margin-top:16px}figure{margin:0;overflow:hidden;border-radius:12px;background:#242833}svg{display:block;width:100%;background:#34363e}figcaption{padding:10px 15px}aside button{text-align:left;padding:14px;line-height:1.6}small{display:block;opacity:.86;margin-top:6px}p{color:#b0bcd4}b{color:#7fb8ff}em{font-style:normal;color:#ffae71}label{cursor:pointer}input{accent-color:#92b7ff}@media(max-width:820px){main,aside{grid-template-columns:1fr}}
</style>
<header>AOEM　/　ASR STUDIO　 ·　DRAWOVER <a href="review.html">动态与布线 ↗</a></header>
<h1>白模辅助线　<span id="title"></span></h1>
<nav id="views"></nav>
<nav><button id="all">口周</button><label><input type=checkbox checked id="blue"><b>参考线</b></label><label><input type=checkbox checked id="orange"><em>修正前</em></label><label>线条透明度 <input type=range min=0 max=100 value=90 id="alpha"></label></nav>
<label><input type=checkbox id="geo" checked>同深度最近点中线（紫色）</label> <label id="probe"><input type=checkbox id="tops">亮度变化测点（粉色）</label><main></main><aside></aside>
<p>点击下方部位卡片同步放大三栏。蓝线按参考图勾画，橙线来自上一版白模。紫线取上下唇在同一深度最接近处的中点，无法判定真实接触压力。唇峰和下唇边界为估计。右栏保留这两组固定线，便于检查新轮廓。辅助线是视觉判断，阴影、睫毛和皮肤颜色会影响边界。按空格隐藏或显示线条。</p>
<script>
const data=RECORDS,el=id=>document.getElementById(id)
let view=0,part=-1,show=true
function button(parent,text,active,fn,note){
 const b=document.createElement('button');b.textContent=text;b.className=active?'on':'';b.onclick=fn
 if(note){let s=document.createElement('small');s.textContent=note;b.append(s)}
 parent.append(b)
}
function draw(){
 const d=data[view],cards=document.querySelector('aside'),main=document.querySelector('main')
 el('title').textContent=d.name
 el('probe').hidden=!d.marks[1].length
 cards.replaceChildren();main.replaceChildren();el('views').replaceChildren()
 data.forEach((r,i)=>button(el('views'),r.name,view===i,()=>{view=i;part=-1;draw()}))
 d.lines.forEach((r,i)=>button(cards,'0'+(i+1)+'　'+r.title,i===part,()=>{part=part===i?-1:i;draw()},r.note))
 let crop=d.crop
 if(part>=0){
  const points=d.lines[part].reference.flatMap(a=>a.slice(1))
  const xs=points.filter((_,i)=>!(i%2)),ys=points.filter((_,i)=>i%2)
  const size=Math.max(76,Math.max(...xs)-Math.min(...xs)+28,Math.max(...ys)-Math.min(...ys)+30)
  crop=[(Math.min(...xs)+Math.max(...xs)-size)/2,(Math.min(...ys)+Math.max(...ys)-size)/2,size,size]
 }
 const line=(commands,color)=>'<path d="'+commands.map(a=>a.join(' ')).join(' ')+'" fill="none" stroke="'+color+'" stroke-width="1.8" vector-effect="non-scaling-stroke" stroke-linecap="round"/>'
 for(let i=0;i<3;i++){
  const f=document.createElement('figure'),cap=document.createElement('figcaption')
  cap.textContent=['01　V09B 参考','02　原始白模','03　修正候选'][i];f.append(cap)
  const box=i?[d.x,d.y,1240*d.s,900*d.s]:[0,0,504,504]
  let paths=''
  for(let [j,r] of d.lines.entries()){
   if(part>=0&&part!==j)continue
   if(i&&el('orange').checked)paths+=line(r.baseline,'#ff984b')
   if(el('blue').checked)paths+=line(r.reference,'#2684ff')
  }
  if(el('geo').checked&&i&&(part===-1||part===0)){
   paths+=line(d.geometry[i].map(([x,y],k)=>[k?'L':'M',x,y]),'#9250fa')
  }
  if(el('tops').checked&&(part===-1||part===0)){
    for(const [x,y] of d.marks[i]) paths+='<circle cx="'+x+'" cy="'+y+'" r=".88" stroke="white" stroke-width=".5" fill="#ff5488"/>'
  }
  f.insertAdjacentHTML('beforeend','<svg viewBox="'+crop.join(' ')+'"><image x="'+box[0]+'" y="'+box[1]+'" width="'+box[2]+'" height="'+box[3]+'"/><g opacity="'+(show?el('alpha').value/100:0)+'">'+paths+'</g></svg>')
  f.querySelector('image').setAttribute('href',d.urls[i]);main.append(f)
 }
}
el('all').onclick=()=>{part=-1;draw()}
for(let id of ['blue','orange','alpha','tops','geo'])el(id).oninput=draw
document.onkeydown=e=>{if(e.code==='Space'&&!e.repeat){e.preventDefault();show=!show;draw()}}
draw()
</script></html>"""
(root.parent/'guides.html').write_text(page.replace('RECORDS',json.dumps(rows).replace('<',r'\u003c')),encoding='utf8')
