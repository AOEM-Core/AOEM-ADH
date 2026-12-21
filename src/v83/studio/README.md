# Closed lid slope adjustment
Use a registered paired static frame, preserving the original archive.

    python -B curve.py INPUT.npz RESULT.npz .075 .78 .053

The three parameters specify central travel, attenuation and lateral lift. The fit uses the measured rim minimum and interpolates station displacements over the shell. Check extrema separately around the corners and on the main arc. Run v74 front_arc, v77 visible_side, v80 distances, v73 audit against the original parent and v74 Blender readback before preview. A lower mean slope error does not guarantee agreement of the first chord or of the projected seam location.
