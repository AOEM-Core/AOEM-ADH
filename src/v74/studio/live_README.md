# ASR Studio Live 14.74

Read-only Windows Vulkan inspector. Run from this folder in an x64 MSVC developer shell with Python, NumPy, Pillow, CMake, Ninja and Qt 6.10.3 including Quick, GuiPrivate and ShaderTools. Use fresh local paths outside source control. Staging reuses v69 CMake and v46 lighting, math and vertex shader. Optional branding remains local.

```text
python -B live_prepare.py STAGE/source
cmake -G Ninja -S STAGE/source -B STAGE/build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=QT_ROOT
cmake --build STAGE/build
QT_ROOT/bin/windeployqt.exe --release --no-translations --qmldir STAGE/source STAGE/app/ASRLive.exe
```

Use show.py for new tagged comparisons. Create a V09B subfolder below the app directory. Write the primary V13 live.asrq and reference.asrq to the app directory and the alternate pair to its V09B subfolder. Snapshots use ASRQUAD2 with up to 4096 tagged mesh edges. The sender checks both branches against their own topology and verifies contact before encoding.

* S or the eye badge cycles 73°, 90° and 45° with the nose to the left. Startup uses 73°. The pivot is the mean of positive-X rim segment midpoints from the first tagged snapshot, retained for all comparisons. Dragging in a profile view rotates around that eye. F returns to a full front view.
* B or the branch badge switches V13 and V09B while retaining the selected candidate or reference. Space swaps candidate and reference within that family. A missing or invalid destination keeps the previous mesh.
* W toggles white clay and wire display. A switches cage and dense wire modes. F resets the camera. Drag with the left mouse button to rotate or the right to pan. Scroll to zoom.
* G or the guide badge cycles rim guides, X-ray contact and hidden guides. Cyan follows the full upper rim on row 0 (tag 1, columns 0–72). Orange follows two support rows on the same upper lid (tag 2, rows 4 and 8, columns 11–68). Both sides of a new comparison use the same intervals. Older archives tagged with v73 use columns 11–64 for all three rows. The yellow trace uses tag 3 with depth overridden only for this explicit X-ray overlay. It shows the shared contact path even through the head. Display widths are in pixels. Use geometry for distance measurements.
* X or the globe badge toggles a translucent blue view of the actual eye triangles. It works over the white clay, control cage and dense mesh. Turning it off restores the normal display. This is an inspection overlay and never moves a vertex.

## Eye mesh projection

The auxiliary triangle table in ASRQUAD2 must contain the two globes split by the X=0 plane. If the table is missing, a face crosses this plane, a triangle uses a head vertex or either side is empty, the badge is unavailable. The reader cannot verify tissue labels. Supply eye triangles only.

The renderer sends the same vertex buffer through the same orthographic camera. It compares the two rotated mesh bounds in the image plane. When those rectangles intersect, it shows only the nearer globe, determined by the midpoint of its depth range. Otherwise both appear. The conservative test may hide the far globe just before the two outlines touch. No fitted spheres are used.

The face and overlay have separate depth intervals in the same pass. A depth prepass selects the front eye surface and a stencil protects guide samples and limits blue blending to once per multisample. Opacity is 38%. The overlay ignores skin depth intentionally. It cannot certify penetration, clearance or thickness.

## Visual regression

Use a disposable deployment at 100% display scaling with four distinct tagged snapshots of the same topology and frame. The primary snapshots should retain the same eye meshes. Run the following commands separately in the deployment directory. Each test places the window outside the desktop, records frames and exits. Supply a new test directory when changing snapshots.

```text
ASRLive.exe --globe-check
ASRLive.exe --profile-check
ASRLive.exe --guide-check
ASRLive.exe --branch-check
python -B SOURCE/live_check.py .
```

The 27 globe captures cover the opposite profiles, both eyes in front view, a pitched oblique camera, clay, control cage, dense wire, contact guides and reference switching. Nine frame pairs are checked against an independent software rasterization of the packed triangles. The expected eye selection is fixed for these views. Only a one-pixel contour band is excluded for multisampling. The test checks the premultiplied blue-minus-red channel difference over the original image within four 8-bit levels and verifies opaque guide colours separately. It requires no overlay outside the projected mask plus the boundary band. The other 38 captures check existing profile, branch and guide controls. These tests exclude interface chrome. No private snapshots or captured images are included in the source tree.
