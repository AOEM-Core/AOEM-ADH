# Static meridian fit

Use the chart format of v74, a calibrated v73 side drawing and its local camera JSON. Supply a fresh destination. The last number weights retention of the original rim relative to the adjacent strips.

~~~text
python -B tangent.py SOURCE.npz IMAGE CONFIG OUTPUT.npz 8
python -B ../../v73/studio/turns.py IMAGE CONFIG RESULT.json A=SOURCE.npz B=OUTPUT.npz
~~~

The solver rotates material on measured meridians. Validate rim tangents separately from support tangents. Repeat the v74 front projection, perspective comparisons, Blender overlap audit and evaluated scene readback for each candidate. This is an experimental static fit.
