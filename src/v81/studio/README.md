# Registered static eye surface
Use local, registered, index-compatible meshes. Add src/v74/studio to PYTHONPATH. Run in a separate workspace with fresh outputs.

    python -B orbit.py INPUT REFERENCE STAGE.npz .20
    python -B surface66.py STAGE.npz REFERENCE RESULT.npz --gain .5

The first pass samples the forward depth residual in a shared spatial field. It attenuates radial changes near the eye. The second uses two oblique depth maps and locks the resulting rims. Validate against the original parent with v73 audit.py, v74 oblique.py and readback.py and v80 distances.py. The oblique views are related geometry checks and cannot prove independent likeness. Coordinates are in model units.
