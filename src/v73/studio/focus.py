"""Render the same actual edge paths twice, with and without guide colours."""
from pathlib import Path
import json
import sys
from PIL import Image
from review import view,write,base,new,out,label,revision


def main():
    report=json.loads(Path(sys.argv[7]).read_text(encoding='utf-8-sig'))
    yaw=report['yaw_deg']
    w,h=752,364
    sheet=Image.new('RGB',(w*2+4,2*h+192),'#101e2e')
    text=write(sheet)
    text(21,17,'闭眼走线    /    '+('%g°'%yaw)+' 斜侧面',28)
    text(w*2-18,21,'鼻尖朝左     ·     青色为上睑外缘     ·     橙色为上睑两排支撑边',20,'#bfd6ea','rt')
    for i,(d,title) in enumerate(((base,label),(new,revision))):
        x=i*(w+4)
        text(x+21,69,title,21,('#c7d6e4' if not i else '#71ead8'))
        for j,mode in enumerate((True,'plain')):
            sheet.paste(view(d,-yaw,[32,-3.7,77.5],30,w,h,mode),(x,108+(h+4)*j))
        path=report['trials'][sys.argv[8+i]]['1']['rim']['chords_deg']
        parts=['%+.1f°'%path[p] for p in ('36-42','42-48','48-56','56-64')]
        text(x+21,h*2+128,'上睑外缘       '+'     →     '.join(parts),21,'#e1edf6')
    text(21,h*2+166,'从鼻侧往眼尾读。取画面右眼的同一组网格点，正值向上，负值向下。角度截至青线末端，眼角回转段另计。',16,'#a5bed5')
    with (out/'focus.png').open('xb') as f:
        sheet.save(f,format='PNG')


if __name__=='__main__':
    main()
