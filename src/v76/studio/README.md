# Static view-constrained lid sweep

Use a closed v74 chart and v73 profile calibration. The first weight restrains the frontal trough and the second controls the rise into the temporal corner. The second pass uses the registered reference surface with fixed globe positions.

~~~text
python -B sweep.py BASE.npz SIDE CAL STAGE.npz 10 1.73
python -B ../../v74/studio/contour.py STAGE.npz REGISTERED.npz RESULT.npz --lower-gain .42
~~~

Repeat the v73 turns and audit checks and the v74 front arc, oblique and Blender readback checks on fresh outputs. Compare each rim independently of both support strips. Retain the earlier model if rounded contact fails even when the unrounded mesh passes. Calibration drawings are fit inputs. No motion is generated.
