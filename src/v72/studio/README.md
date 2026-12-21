# Closed eyelid grid direction study

Work on a static evaluated mesh of a head and two eyes. The two front wire crops can have different line counts. Each supplies a local field of row and column directions measured relative to the eye corners. The fit redistributes vertices on each source surface. It retains the original face indices, selected rim edges, paired contacts and globe geometry. The shape of the closed seam therefore comes from the source. This procedure does not infer a rest cage, physical thickness, new connectivity or a rig.

## Local inputs

Run from this folder with Python, NumPy, SciPy and Pillow. The mesh archive follows v70. Use a fresh OUT directory per input and keep templates, snapshots, measurements, calibration files and imagery outside version control.

* FRONT and DETAIL are front wire crops of a closed pose. For each calibration use the JSON format documented in [v71](../../v71/studio/README.md). Check handedness, crop, scale and contrast. Both images supply fitting data.
* SEAL.npz maps the two separate contact paths through ix[hi] and ix[lo]. Order each path from the medial to lateral corner, screen left eye then screen right eye, with equal sample counts per eye.
* Use four pairs of coarse indices in the evaluated data. TOP and BOTTOM are the centers of the upper and lower rim support rows. UP and DOWN point to the adjacent coarse vertex away from the seam. A and B must follow the same eye order. The chart expects four evaluated segments per coarse edge, nine coarse intervals toward either corner, thirteen rows toward the brow and eleven toward the cheek. Check these assumptions against the actual mesh.

## Fit and inspect

~~~text
python -B mixed.py SOURCE.npz OUT/upper.npz OUT/patch.npz SEAL.npz FRONT CAL_FRONT DETAIL CAL_DETAIL TOP_A UP_A TOP_B UP_B BOTTOM_A DOWN_A BOTTOM_B DOWN_B
blender -b --factory-startup --disable-autoexec --python-exit-code 1 -P ../../v71/studio/check.py -- SOURCE.npz OUT/patch.npz
blender -b --factory-startup --disable-autoexec TEMPLATE.blend --python-exit-code 1 -P ../../v71/studio/export_static.py -- OUT/patch.npz OUT/NEW.blend
python -B review.py SOURCE.npz OUT/patch.npz OUT FONT FAMILY REVISION
python -B ../../v69/studio/compare.py SIX_REFERENCE OUT --label LABEL
~~~

Use a matching template and a font with Chinese glyphs. For each image set ADH_FLOW_CONFIG to its calibration file and choose a distinct NAME.

~~~text
python -B ../../v71/studio/paired.py SOURCE.npz OUT/patch.npz IMAGE OUT/upper-NAME.csv
python -B audit_flow.py SOURCE.npz OUT/patch.npz IMAGE CALIBRATION OUT/lower-NAME.csv
~~~

The paired reports use the same cage segments in both versions within each fit window. Angular error measures the absolute tangent difference modulo half a turn. The lower report also measures 3D turning angles and spacing ratios over the full lower charts. Check both tails and averages. A smaller projected error can coincide with a sharper turn in 3D. The Blender audit is local to changed faces. Surface distances there are sampled and can differ greatly from vertex travel.

## Compare two source families

Use identical topology, coordinates and pose. Give contact_plot an existing empty output folder and v09_check a new path. The latter reads a frame-to-state mapping, a states array and the two pose caches with matching ix and cache arrays. It checks source registration, locked eyes and contact positions. Its oblique depth maps use shared virtual cameras with the first family as the reference. They do not constitute independent identity validation.

~~~text
python -B contact_plot.py OUT09/patch.npz OUT13/patch.npz DIR FONT
python -B v09_check.py BASE09 BASE13 SEAL FRAMES STATES CACHE09 CACHE13 DIAGNOSTIC_NEW --trial Trial13 V13 OUT13/patch.npz --trial Trial09 V09B OUT09/patch.npz
python -B show.py APP_DIR BASE13 OUT13/patch.npz Ref13 Trial13
python -B show.py APP_DIR/V09B BASE09 OUT09/patch.npz Ref09 Trial09
~~~

See [Live build and controls](live_README.md) to prepare the two local snapshot directories. The contact overlay draws one of the two coincident edge paths. Measure contact width and internal structure separately if required.
