# ASR Studio 14.23

Build as in v19/studio. Local sculpting and optional region generation are described in v21/studio and v22/studio. No references, character or calibration data are distributed.

Run Python fit.py YA14.bin views.json output_dir with NumPy and SciPy. Use a fresh output directory. The input contains pose (184 static controls, channels 12–158 zero) and views (a mapping keyed by view ID). Each view supplies camera [originX, originY, projectedScale, yawDegrees], hold (boolean excluding it from the solve), curve rows [y, sideSign, x], and marks rows [i, j, k, wi, wj, wk, x, y] using packed vertex IDs and barycentric weights. Units are source pixels and a 90-unit scale reference. Positive Y points down in images. Only provide pre-calibrated views. No automatic image detection.

The output includes a standalone character and mean, 95th percentile and maximum errors before and after. Keep files local. Place views.json next to the app and candidate.ya14 in Characters. Fit loads that character as an undoable change. Error compares the current mesh at the calibrated angle with a matching catalog view. Use Reset fit after moving the photo. Blue marks errors below 1 px, amber below 3 px, pink all larger errors. This is a silhouette comparison.
