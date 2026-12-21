# ASR Studio Live 14.70

Read-only static mesh inspector for Windows and Vulkan. Build from this directory using an x64 MSVC developer shell, Qt 6.10.3 with Quick, GuiPrivate and ShaderTools, CMake, Ninja and Python. Use new local stage and app directories outside source control. Staging reuses the v69 CMake file and v46 math, lighting and shaders. Branding assets are optional.

```
python -B live_prepare.py STAGE/source
cmake -G Ninja -S STAGE/source -B STAGE/build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=QT_ROOT
cmake --build STAGE/build
QT_ROOT/bin/windeployqt.exe --release --no-translations --qmldir STAGE/source STAGE/app/ASRLive.exe
```

Use NumPy and trusted local inputs. The v69 sender handles the `fit` vertex array (N × 3), `q` quad indices (M × 4) and optional guides. The new sender preserves ASRQUAD1 for legacy inputs. ASRQUAD2 adds optional `extra` triangles (T × 3) and `cage` edge segments (E × 2). All tables index the same vertices. Each cage segment must follow a quad edge. A coarse edge can span multiple segments on the evaluated surface.

```
python -B live_publish.py STAGE/app REFERENCE_NPZ REF --baseline
python -B live_publish.py STAGE/app CANDIDATE_NPZ LIVE
STAGE/app/ASRLive.exe
```

Repeat the second command to refresh the live view. Space swaps reference and candidate while retaining the camera. W switches between clay and the control cage. A switches between cage and full mesh. F resets the front camera. The control cage omits triangle wires and keeps the solid eye surfaces. When the input has no cage, wire mode displays the full mesh.

For a visual smoke test, publish both inputs to a disposable deployment with an extended candidate and a legacy reference, then run `ASRLive.exe --cage-check` there. The test closes its own window after capturing six images, numbered 0 through 5. They show cage, full mesh, clay, cage, reference and restored cage. Compare the viewport in images 0, 3 and 5 for exact restoration. This tests display and camera consistency only.
