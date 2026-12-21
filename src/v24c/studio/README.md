# 14.24C · Local contour and sheet correction

This offline extension uses the Studio 14.24 format, NumPy, SciPy, and Blender 5.3. It leaves the topology and all camera parameters fixed. Paths below are placeholders for trusted local files. Use new output directories. No assets are included.

1. Supply a v24 fit directory B containing fit.npz and candidate.ya14, its calibrated views JSON, and a Boolean packed vertex mask in region.npy. This pass is tuned for paired ears in the 90-unit eye-spacing convention. Only use it where the unselected mesh still spans every target scan line.
2. Run Python region_fit.py B views.json region.npy trial. The active silhouette optimizer uses compact local responses, separate side and height updates, and an error penalty on extreme rows. Compare the full exported mesh against every reference before choosing any result.
3. Run Blender in background with --factory-startup --disable-autoexec --python-exit-code 1 -P crossings.py -- B/fit.npz region.npy seeds.npy. Inspect the pairs before continuing. Only use the next step if the selected pairs are genuinely intersecting, oppositely oriented front and back sheets that should separate along local Z. Do not use this for intentional contact or folds.
4. Run Python separate.py trial seeds.npy corrected. This uses the B crossings as seeds on the unchanged topology. It computes barycentric constraints on the vertices of the projected triangle overlaps and regularizes depth displacement over the edge graph. Smoothing can extend into neighboring vertices. The clearance threshold is in model units.
5. Re-run crossings.py on corrected/fit.npz with a new output file. Also test both rest and moving geometry using Studio --contacts --candidate and the v24 Blender checks. The projected constraints alone do not establish global collision freedom.

Keep local calibration, fitted geometry and crossing sets out of source control.
