# Closed portrait mesh and projected cage inspection

Use the static F09 archives and coordinate convention in [v73](../../v73/studio/README.md). This branch retains the ordered quad chart and independent globes and paired lid boundaries in the snapshot. It changes spatial positions and sampling along existing strips. It keeps the original face connectivity. Use local inputs and new output names. Python dependencies include NumPy, SciPy and Pillow. Blender checks require the matching coarse mesh and static template.

## Reproduce the static variant

OLD carries the v73 V13 closed pose with two lid charts. REF is the matching registered historical mesh. FRONT is a calibrated 914 by 803 upright drawing with two lateral pairs of region marks and a nose mark. SIDE is a 1926 by 842 pair with marked source at left and wire target at right. MARK is a frontal orthographic capture with both globe overlays and two vertical location marks. The frames and settings below refer only to this calibration. Supply your own calibrated frames and chart data for a different subject.

~~~text
python -B unfold.py OLD REPAIRED
python -B relief.py REPAIRED REF C --bend 6 --slope .6 --support 48 --fair 25
python -B span.py C WIDE --half-span 14.15 --travel 2.95 --release .7
python -B ring.py WIDE O --bend .072 --sag .087 --bottom .447 --profile .40 --exponent 3.8 --slope 4.6 --offset -.21
python -B unfold.py O CLEAN
python -B bridge.py CLEAN BRIDGE --image FRONT --anchors 400 560 378 --gain 1.5
python -B fan.py BRIDGE FRONT ORBIT --frame 480 355.6 6.25
python -B jaw.py ORBIT TEMPLE --temple --ref SIDE --source-frame 240 398 5 --target-frame 1151 372 5.58 --strength 2.35
python -B jaw.py TEMPLE P --ref SIDE
python -B relief.py P REF Q --bend 3.4 --slope .55 --support 44 --fair 17
python -B fair.py Q R --scale 4.15
python -B contour.py R REF S
~~~

Use a distinct .npz path per uppercase mesh argument. The first and second unfold passes check both choices of quad diagonal. The span pass redistributes the medial pocket and rotates the temporal corner around a fitted globe. The ring pass fits a frontal arch and profile while rotating the lid material along meridians. The bridge, fan and jaw passes use projected line families and reproject onto the existing skin. Fairing follows regular strips, stopping at poles. The last pass treats depth above and below the fissure separately. It protects the rim paths and contact pairs, with a depth mask to attenuate changes toward the inner wall. Inspect the resulting wall before using this outside the fitted pose.

## Checks

~~~text
python -B register.py MARK C S
python -B flow_scores.py FRONT SIDE C R S
python -B front_arc.py FRONT C S ARC_DIR --label 74S --font FONT
python -B lateral.py C S SIDE_OUT.png FONT --after 74S --yaw 86.84 --pitch 1.44
python -B five.py C S FIVE_DIR --font FONT --label 74S
python -B oblique.py REF C S OBLIQUE_DIR --font FONT --previous-label 74C --label 74S
python -B ../../v73/studio/section.py S SECTION_DIR FONT 74S
python -B ../../v73/studio/historical_views.py REF ORIGINAL_V13 VIEW_DIR --trial 74R V13 R --trial 74S 74R S --font FONT
blender -b --factory-startup --disable-autoexec --python-exit-code 1 -P ../../v73/studio/audit.py -- ORIGINAL_V13 C S
blender -b --factory-startup --disable-autoexec EDIT.blend --python-exit-code 1 -P readback.py -- S
python -B show.py APP_DIR C S BEFORE_LABEL AFTER_LABEL
~~~

Supply a CJK font and fresh paths for new diagnostic output. See [static export and edit cage](../../v73/studio/edit_cage.md) and [Live build and tests](live_README.md). Use the v73 export steps before readback. The earlier visible guide intervals in register.py refer to the original capture. The full rim, lower rim and meeting path have distinct endpoints. Flow scores use the original chord indices, direction families and sampled baseline targets across all variants. Side and frontal drawings are fitting inputs. The virtual projections compare related meshes, including occlusion changes. They cannot establish independent likeness, physical calibration, full contact width or volume retention during motion.
