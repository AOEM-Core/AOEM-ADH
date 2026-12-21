# ASR Studio Live 14.69

Read-only static quad mesh viewer. The viewer imports the v46 math, clay shading and shaders at build time. Static snapshots have their own vertex and quad counts, independent of the editor's rig. Rotation, pan, zoom, wire and clay stay local to this window. No network listener or rig edits.

## Build and deploy

Use an x64 MSVC developer shell with Qt 6.10.3, Quick, GuiPrivate, ShaderTools, CMake, Ninja and Python. Replace the placeholders below with local paths. Keep the stage and runtime directories outside the public source tree.

```
python -B live_prepare.py STAGE/source
cmake -G Ninja -S STAGE/source -B STAGE/build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=QT_ROOT
cmake --build STAGE/build
QT_ROOT/bin/windeployqt.exe --release --no-translations --qmldir STAGE/source STAGE/app/ASRLive.exe
```

Optional local AOEM.png and AOEM.ico assets are read from the v46 source directory during staging. Copy AOEM.ico into STAGE/app for the running window's icon.

## Publish and use

The sender requires NumPy. Each input NPZ contains fit (N by 3) and q (M by 4), in the same axes and units as the static head study. Up to 500,000 vertices and 500,000 quads are accepted. Optional rows of shape (2,8,40) identify the upper rim and two support paths using the v68 ordering. These indices must follow real edges. Omit rows for other charts.

```
python -B live_publish.py STAGE/app REFERENCE_NPZ REF --baseline
python -B live_publish.py STAGE/app CANDIDATE_NPZ LIVE
STAGE/app/ASRLive.exe
```

Run the second command again to refresh the candidate without resetting the camera. Switch reference with Space, wire with W, front with F. Left drag rotates, middle or right drag pans. Scroll to zoom. Pause holds the last valid snapshot. WAIT or INVALID retains any previously accepted mesh. A packet digest detects damage and does not authenticate a source. Use trusted local files only.

## Smoke test

Copy a deployed app into a new disposable directory. Run `python -B live_test.py DISPOSABLE_APP REFERENCE_NPZ CANDIDATE_NPZ` with two visually different meshes. The script writes test inputs and five PNGs in that copy, changes topology, toggles wire and clay, corrupts the candidate and restores the reference. It checks viewport pixels, including exact restoration. This checks geometry transport and display only. It does not test anatomical fidelity or frame rate.
