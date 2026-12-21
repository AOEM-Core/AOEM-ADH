# Preserve radial placement across a commissure turn

Supply matching static registered meshes before and after the corner turn. Add src/v74/studio to PYTHONPATH. Use new outputs.

    python -B blend.py BEFORE TURNED STAGE.npz .6 1
    python -B ../../v81/studio/surface66.py STAGE.npz REGISTERED RESULT.npz --gain .35

Recheck the terminal edges and both diagonals. Compare distances.py against BEFORE using the actual globe triangles. A radial fit alone cannot certify inner wall thickness. Run the v73 audit, v74 oblique and Blender readback checks. These are local static studies.
