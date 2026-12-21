"""Stage a standalone Live build without loading the v46 session or editing it."""
from pathlib import Path
from shutil import copyfile
import sys

src = Path(__file__).resolve().parent
v46 = src.parents[1] / 'v46' / 'studio'
stage = Path(sys.argv[1]).resolve()
stage.mkdir(parents=True, exist_ok=True)
if any(stage.iterdir()) and not (stage / '.live74').exists():
    raise RuntimeError('Use a new empty staging directory')
(stage / '.live74').touch()
copyfile(src / 'live_globe.frag', stage / 'globe.frag')
for file in ('app.rc', 'AOEM.ico', 'AOEM.png', 'skin.vert'):
    if (v46 / file).is_file():
        copyfile(v46 / file, stage / file)
copyfile(src / 'live_skin.frag', stage / 'skin.frag')
for file in ('live_main.cpp', 'live_mesh.h', 'live_render.cpp', 'live_shell.qml'):
    copyfile(src / file, stage / file)
copyfile(src.parents[1] / 'v69' / 'studio' / 'live_build.txt', stage / 'CMakeLists.txt')
with (stage / 'CMakeLists.txt').open('a', encoding='utf-8') as f:
    print('\nqt_add_shaders(ASRLive eye PREFIX "/asr" FILES globe.frag)', file=f)
core = (v46 / 'Core.h').read_text(encoding='utf-8-sig').split('struct Rig {')[0]
light = (v46 / 'Viewport.cpp').read_text(encoding='utf-8-sig')
light = light[light.index('// Orthographic'):light.index('class Renderer:')]
(stage / 'math69.h').write_text(core, encoding='utf8')
(stage / 'light69.h').write_text(light.replace('EditorRig', 'Snapshot'), encoding='utf8')

# Branding assets remain local. Omit their references in unbranded builds.
if not (stage / 'AOEM.png').exists():
    shell = stage / 'live_shell.qml'
    qml = shell.read_text(encoding='utf-8-sig')
    qml = qml.replace('source: "qrc:/ui/AOEM.png"', 'source: ""')
    shell.write_text(qml, encoding='utf-8')
