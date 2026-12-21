"""Build an isolated ASR Studio review window using v46 Qt/QRhi sources."""
from pathlib import Path
import sys,shutil
here=Path(__file__).resolve().parent
src=here.parents[1]/'v46/studio'
out=Path(sys.argv[1])
out.mkdir(parents=True,exist_ok=True)
for p in src.iterdir():
    if p.suffix in ['.cpp','.h','.frag','.vert','.qml','.rc','.ico','.png'] or p.name=='CMakeLists.txt':
        shutil.copyfile(p,out/p.name)
def patch(name,needle,replacement):
    p=out/name
    s=p.read_text(encoding='utf-8-sig')
    assert s.count(needle)==1,needle
    p.write_text(s.replace(needle,replacement),encoding='utf8')
patch('Panel.h','#include "Rig.h"','#include "Rig.h"\n#include <QCryptographicHash>\n#include <QFile>\n#include <cstring>')
patch('Panel.h',' Viewport(){',(here/'Stream.h').read_text(encoding='utf-8-sig')+'\n Viewport(){')
patch('Viewport.cpp','class Renderer:public QQuickRhiItemRenderer{','class Renderer:public QQuickRhiItemRenderer{\n std::shared_ptr<const std::vector<V>> live;')
patch('Viewport.cpp','lighting=item->clayLight;', 'live=item->mesh;lighting=item->clayLight;')
patch('Viewport.cpp','auto v=rig->surface(a,offsets,camera,nullptr,guard);','''std::vector<V> v;
  if(live){
   v=*live;
   Spin spin(camera.yaw,camera.pitch);
   for(auto& p:v)p=spin(p,{0,0,-100});
  }else v=rig->surface(a,offsets,camera,nullptr,guard);''')
shutil.copyfile(here/'Live.qml',out/'Main.qml')
shutil.copyfile(here/'Live.cpp',out/'main.cpp')
