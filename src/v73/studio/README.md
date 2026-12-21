# Closed lid surface and edge directions

Work on separate static snapshots with the topology described in [v72](../../v72/studio/README.md). Use Python with NumPy, SciPy and Pillow, and an isolated Blender background process. Keep inputs, generated results, camera and crop calibrations outside this source tree. Supply empty output directories. The scripts expect the existing chart layout and a registered right/up/forward coordinate frame in model millimetres.

## Build a local comparison

Substitute local paths for the uppercase arguments. The two front calibration files follow the v71 format. A side calibration JSON supplies shape as height and width, roi as left, top, right and bottom, split_y as a full-image row separating ambiguous colours, and yaw in degrees. The side image must show a cyan rim and two separated orange support rows above it. Check the extracted tracks before using this fit on other drawings.

~~~text
python -B refine.py BASE.npz FRONT CAL DETAIL CAL2 GRID.npz
python -B depth_fit.py GRID.npz REGISTERED.npz DEPTH.npz
python -B arc.py DEPTH.npz SIDE SIDE_CAL PROFILE.npz
python -B support.py PROFILE.npz RELIEF.npz --advance 1.03 --hollow .65 --recession .41 --blur 2.35 --cap .56
python -B refine.py RELIEF.npz FRONT2 CAL3 DETAIL CAL2 RESULT.npz --profile --fairness 7 --alignment 4.45 --lower-weights 6.4 5.1 --medial .81
~~~

The first pass slides vertices on the original grids. A low frequency depth field brings the surrounding skin towards a registered reference. The profile fit changes latitude on measured meridians, including both separate contact paths. It adjusts column directions before fairing the upper patch. Only the angular step conserves radius exactly. The support pass estimates the upper shell and lifts the lower margin relative to the same globe. It interpolates towards the measured cheek slope. The optional local relief tapers to zero at the globe's projected lower boundary. The last fit locks the first nine rows of the upper chart and both meeting paths. No animation, collision response or new tissue layer is created.

## Inspect

~~~text
blender -b --factory-startup --disable-autoexec --python-exit-code 1 -P audit.py -- ORIGINAL.npz PROFILE.npz RESULT.npz
blender -b --factory-startup --disable-autoexec LOCAL.blend --python-exit-code 1 -P ../../v71/studio/export_static.py -- RESULT.npz OUTPUT.blend
python -B measure_flow.py PROFILE.npz RESULT.npz FRONT2 CAL3 FLOW.json
python -B turns.py SIDE SIDE_CAL TURNS.json A=BASE.npz B=RESULT.npz
python -B focus.py BASE.npz RESULT.npz OUT FONT OLD NEW TURNS.json A B
python -B review.py PROFILE.npz RESULT.npz OUT FONT OLD NEW --all
python -B support_view.py PROFILE.npz RESULT.npz OUT FONT OLD NEW
python -B cap_view.py RESULT.npz OUT/cap.png FONT LABEL
python -B section.py RESULT.npz OUT FONT LABEL
python -B historical_views.py REGISTERED.npz ORIGINAL.npz NEW_DIR --trial NEW V13 RESULT.npz --font FONT
~~~

The audit retains raw triangle overlaps. It classifies intended paired contact separately using double precision edge intersections, coplanar clipping and an inset test. It checks retained topology, globe positions, folds and new intersections against the original. Broad-phase tests outside the enumerated seam stars can miss coplanar overlaps. A passing audit is not a guarantee of contact width, shell thickness or anatomical accuracy.

The direction errors use fitted images. The cap graphic uses the projected near globe and the height of the contact point in its central sagittal cut. Its percentages measure height only. The perspective comparison uses virtual cameras on related meshes. Differences in first-hit visibility can dominate individual rays. Neither check is independent evidence of identity.

See [editable cage](edit_cage.md) and [Live viewer](live_README.md) for editing, deployment and view tests.
