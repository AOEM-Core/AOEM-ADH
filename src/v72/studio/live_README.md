# ASR Studio Live 14.72

Read-only Windows Vulkan inspector. Run from this folder in an x64 MSVC developer shell with Python, NumPy, Pillow, CMake, Ninja and Qt 6.10.3 including Quick, GuiPrivate and ShaderTools. Use fresh local paths outside source control. Staging reuses v69 CMake and v46 lighting, math and vertex shader. Optional branding remains local.

```text
python -B live_prepare.py STAGE/source
cmake -G Ninja -S STAGE/source -B STAGE/build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=QT_ROOT
cmake --build STAGE/build
QT_ROOT/bin/windeployqt.exe --release --no-translations --qmldir STAGE/source STAGE/app/ASRLive.exe
```

Use show.py for each tagged comparison. Create a V09B subfolder below the app directory. Write the primary V13 live.asrq and reference.asrq to the app directory and the alternate pair to its V09B subfolder. Snapshots use ASRQUAD2 with up to 4096 tagged mesh edges. The sender checks both branches against their own topology and verifies contact before encoding.

* B or the branch badge switches V13 and V09B while retaining the selected candidate or reference. Space swaps candidate and reference within that family. A missing or invalid destination keeps the previous mesh.
* W toggles white clay and wire display. A switches cage and dense wire modes. F resets the camera. Drag with the left mouse button to rotate or the right to pan. Scroll to zoom.
* G or the guide badge cycles rim guides, X-ray contact and hidden guides. Cyan and orange mark the two outer edge families (tags 1 and 2). The yellow trace uses tag 3 with depth overridden only for this explicit X-ray overlay. It shows the shared contact path even through the head. Display widths are in pixels. Use geometry for distance measurements.

## Visual regression

In a disposable deployment with four distinct tagged snapshots at 100% desktop scaling, run ASRLive.exe --branch-check and then ASRLive.exe --guide-check. Each command captures thirteen static views in the application folder and exits. Run python -B live_check.py TEST_APP_DIR to check guide visibility, geometry changes, reference switching and pixel restoration after switching back. The branch test uses a rotated, panned and zoomed view. The check excludes interface chrome. No private snapshots or captured images are included in the source tree.
