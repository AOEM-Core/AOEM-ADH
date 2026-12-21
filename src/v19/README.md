# ASR Studio v18 editor audit

Windows, MSVC C++20, Ninja, matching Qt 6.10.3 including GuiPrivate, Python with NumPy and SciPy. Optional Blender 5.3. Build beside src/v18. Use a trusted local asset directory matching the runtime. If the neutral asset was regenerated, supply the same ASR_GENERAL_SHA256 CMake setting used for the editor. Run in a new empty output directory per asset. Do not publish results containing meshes or local files.

```powershell
cmake -S "$repo/src/v19" -B "$work/build" -G Ninja -DCMAKE_BUILD_TYPE=Release "-DCMAKE_PREFIX_PATH=$qt"
cmake --build "$work/build"
$env:PATH="$qt/bin;$env:PATH"
Set-Location $output
& "$work/build/audit.exe" $assets
python "$repo/src/v19/measure.py" $assets
python "$repo/src/v19/isolation.py" $assets
blender -b --factory-startup --disable-autoexec --python-exit-code 1 -P "$repo/src/v19/contacts.py" -- $template
```

- audit.cpp calls Panel directly. The stage is 960 by 820 logical pixels at unit zoom. Positive drag Y points down. The back handle is excluded at zero yaw. Oblique cases probe the solver irrespective of occlusion. Each trial starts at rest. Each committed drag must undo and redo exactly. The save test checks pose and key values only.
- measure.py uses the deployed DLL. Count a hit if final Euclidean error is at most 2 px for an 8 px target. The neutral edition scored 74/116 at zero yaw, with 28 movements below 1 px. This is a directional coverage test, not a user satisfaction score. A normal change over 90 degrees or area below 10 percent of rest is a review flag, not proof of invalid anatomy. Random tests use seed 19.
- isolation.py uses bounded least squares on 29 frontal landmarks, equally weighted, with only one requested displacement. Positive Y points up here. Expression, gaze and pose are fixed.
- contacts.py tests non-adjacent triangle pairs on fully labelled faces of the rendered mesh. Supply the original GNM template NPZ. An optional second argument accepts an explicit packed vertex mapping as NPY. Counts are neither penetration depths nor visibility measurements.
