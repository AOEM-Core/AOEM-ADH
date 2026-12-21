# AOEM-ADH

Local head geometry and editing experiments. This source snapshot includes the NumPy ADH evaluator in `src/adh.py`, the C++20 geometry runtime and ASR Studio in `src/v18`. The desktop editor uses Qt Quick, QML and Vulkan. The head runtime exposes a Qt-independent Windows C ABI. This is a standalone prototype intended for future integration with an engine host.

## Build the neutral edition

Use the MSVC 2022 x64 developer shell, CMake 3.24 or newer, Ninja, Python with NumPy, and a Vulkan-capable graphics driver. Install Qt 6.10.3 for MSVC x64 with Qt Quick, GUI private headers, Shader Tools and deployment tools. The renderer uses the version-specific QRhi API. Set QT_ROOT to the Qt kit directory.

Provide the compatible GNM v4 head template, OpenXR head model and sparse 68-point correspondence file under their applicable terms. The generator expects 17,821 template vertices, the 68-channel OpenXR ordering and 383 expression components. Keep these inputs and all generated character data outside source control. Optional artwork files AOEM.png and AOEM.ico can be supplied alongside the QML sources. With no branding files the header uses a fallback symbol.

~~~powershell
python src/v18/generate.py inputs/gnm_head.npz inputs/gnm_openxr_head.npz inputs/head_sparse_68.txt out/app
$pin = (Get-FileHash out/app/YA14.bin -Algorithm SHA256).Hash.ToLowerInvariant()
$env:PATH = "$env:QT_ROOT/bin;$env:PATH"
cmake -S src/v18 -B out/build -G Ninja -DCMAKE_BUILD_TYPE=Release "-DCMAKE_PREFIX_PATH=$env:QT_ROOT" "-DASR_GENERAL_SHA256=$pin"
cmake --build out/build
windeployqt --release --qmldir src/v18 out/app/ASRStudio.exe
Start-Process -FilePath (Resolve-Path out/app/ASRStudio.exe)
~~~

Only pin assets generated from inputs you trust. The neutral edition starts with an empty gallery. The reference library is optional. Use **Import** or drop local images, pick one or two columns, and switch **Align** on to move or scale a reference independently. Turn it off to edit the mesh. R toggles the reference. Coordinates in history are logical viewport pixels, positive right and up. Handle names refer to the front view. Clicking a past action rewinds to immediately before it. Clicking a future action replays through it. History holds up to 96 prior actions in memory. A new edit after undo discards the redo branch. Character files contain pose parameters and timeline keys. They exclude reference images and session history.

Use K to set a key, Space to play, and the arrow keys to step. Save to a new filename. OBJ exports the current evaluated mesh. Photographs are visual guides. The editor does not automatically reconstruct a person or certify a physical scale. Expression combinations can cause intersections. The current shading is a clay preview.

## Runtime and checks

For a headless consumer, configure with `-DASR_RUNTIME_ONLY=ON` and the same asset pin in a separate build tree. The header `src/v18/asr_api.h` describes the entry points. ABI version 2 consumes 184 float32 controls and returns 15,551 XYZ points and 15,389 zero-based quads. The neutral template has a nominal eye spacing of 90 model units. X points right, Y up and Z toward the viewer. Host coordinate conversion and engine integration remain unverified.

Run tests in a disposable local build directory. They write screenshots, logs and comparison buffers there.

~~~powershell
Push-Location out/app
Start-Process -FilePath (Resolve-Path ASRStudio.exe) -ArgumentList '--test' -Wait
./HostProbe.exe
Pop-Location
~~~

The GUI smoke test drives selection, a multi-event drag, undo and redo, local image import, language switching, timeline playback and parameter serialization. HostProbe checks the geometry API against the GUI output. The legacy Python evaluator requires its own compatible local character manifest and is independent of the desktop runtime.

## Source-only repository

Keep photos, model archives, personal character files, compiled binaries, SDKs and credentials local. Verify dependency, model and artwork terms before distributing a build.
