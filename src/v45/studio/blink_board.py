from pathlib import Path
import sys
root=Path(sys.argv[1])
html="""<!doctype html><meta charset="utf-8"><title>14.45 | 闭眼审阅</title>
<style>body{max-width:1320px;margin:auto;font:16px/1.6 "Microsoft YaHei";background:#181920;color:#eee}section{display:grid;grid-template-columns:1fr 1fr;gap:14px}svg,img{width:100%;border-radius:12px}article{background:#22242e;padding:10px}button{border:none;padding:10px 16px;background:#3a4978;color:#fff;border-radius:8px}.off g{display:none}</style>
<h2>闭眼近景　·　内外眼角</h2><button onclick="document.body.classList.toggle('off')">开关批注</button>
<p>蓝线沿原白模闭合边，橙圈为需要核对的两端。暗影及亮斑不能证明穿插或泄漏，另用皮肤和眼球深度检查。</p><section>
<article>14.44 原白模　·　眨眼 <svg viewBox="0 0 1240 900"><image href="../v44/studio/shut/clay2.png" width="1240" height="900"/>
<g fill="none" stroke-width="3"><path d="M466 662Q495 631 526 657C602 678 755 651 843 644" stroke="#486cf2"/><ellipse cx="499" cy="656" rx="41" ry="31" stroke="#ed9c4d"/><ellipse cx="837" cy="644" rx="29" ry="20" stroke="#ed9c4d"/></g></svg></article>
<article>14.44 侧面　·　检查上睑内侧转折 <svg viewBox="0 0 1240 900"><image href="../v44/studio/shut/clay4.png" width="1240" height="900"/><g fill="none" stroke-width="3"><path d="M497 478Q569 647 578 662L705 644" stroke="#486cf2"/><circle cx="576" cy="652" r="46" stroke="#ed9c4d"/></g></svg></article></section>"""
(root/'blink.html').write_text(html,encoding='utf8')
