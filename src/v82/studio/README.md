# Dual-view cheek control flow
Use registered local static meshes and fitting views in the v74 frame. Add src/v74/studio to PYTHONPATH. Use distinct new output paths.

    python -B cheek.py BASE FRONT STAGE.npz --frame 480 355.6 6.25 --side PROFILE --anchor ANCHOR --strength .85 --balance 3
    python -B ../../v81/studio/surface66.py STAGE.npz REGISTERED RESULT.npz --gain .42

The first pass follows the existing anterior surface. Complete cage chords contribute frontal terms and profile terms through the tangent gradient. The second pass fits lateral depth away from the rim. Check both stages using v74 flow_scores.py with the same anchor. Audit with v73 audit.py, v74 oblique.py, v77 visible_side.py and Blender readback before preview. This is a closed static snapshot fit only.
