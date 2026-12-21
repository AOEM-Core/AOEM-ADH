# Static projected lid diagnostics

Start with the registered closed snapshot described in v76. Keep the private inputs outside this tree. Use fresh output names. The final argument of paired.py is an optional angular correction expressed as meridian travel in model units. Zero only aligns already paired meeting points before Blender float storage. The indices remain distinct.

~~~text
python -B paired.py BASE STAGE 0
python -B ../../v74/studio/contour.py STAGE REGISTERED RESULT --lower-gain .35
python -B visible_side.py SIDE CONFIG BASE RESULT
~~~

The last command samples the dark seam on white clay using the v73 guide calibration. Compare only the visible temporal branch. Eight chords span 8 to 92 percent of that projected strip. The fitted cyan guide is a proxy for the seam. Check window clipping and visible globe counts. The fit is view dependent. Repeat the v74 audit, Blender readback and depth checks independently.

signed.py tests signed projected slopes with v76 arguments. roll.py tests the earlier meridian-only variant with the same CLI as paired.py. These two studies are excluded from the final pipeline.
