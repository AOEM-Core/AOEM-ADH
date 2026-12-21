# Static lid latitude bands
Use a registered closed mesh with paired contacts and consistent v74 coordinates. Parameters are model units. Run on a fresh path.

    python -B band.py BASE.npz TRIAL.npz .035 .01 .13 .14
    blender -b --factory-startup --disable-autoexec --python-exit-code 1 -P distances.py -- BASE.npz TRIAL.npz

Distances are unsigned point-to-triangle measurements on moved samples only. Verify intersections separately with the v73 audit using the original parent and run v74 readback on the exported static scene. Compare front_arc and visible_side scores independently. Radial preservation alone cannot guarantee clearance over a corneal bulge.
