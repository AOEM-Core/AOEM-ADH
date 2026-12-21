# Static upper lid edge flow

Use the v70 two-level subdivision archive and a front wire reference of a closed pose. Fit both families of projected tangents in the local canthus frame. The solver samples a smooth interpolant of the existing skin, fixes the rim and patch borders, and leaves eye vertices and all face indices unchanged. The result is a static, evaluated mesh. This does not edit the original rest cage, animation or rig.

## Inputs

Use local files outside version control. Python requires NumPy, SciPy and Pillow. Set ADH_FLOW_CONFIG to a local JSON file. Its fields are shape [height,width], split (image midline x), left and right (each [inner canthus x,positive eye span] in screen order) and vertical [rim y,scale]. Pixel coordinates increase down and to the right. The method pools both sides of the front reference. Check registration and contrast before interpreting any angles.

Use two pairs of indices, one per upper lid. Each pair starts on the central rim and points to its adjacent coarse cage vertex toward the brow. This chart expects nine regular quad columns on each side of that seed and thirteen rows towards the brow. Verify chart orientation and retain the local topology. Grid spacing priors and inspection framing are specific to this branch.

## Run from this folder

Use a fresh output folder OUT. The trial is stored in OUT/patch.npz. Keep the original input and template read only.

```text
python -B lid_flow.py INPUT.npz OUT/patch.npz RIM_A UP_A RIM_B UP_B FRONT_CROP
python -B measure_flow.py INPUT.npz OUT/patch.npz FRONT_CROP OUT/angle.csv
python -B paired.py INPUT.npz OUT/patch.npz FRONT_CROP OUT/paired.csv
blender -b --factory-startup --disable-autoexec --python-exit-code 1 -P check.py -- INPUT.npz OUT/patch.npz
blender -b --factory-startup --disable-autoexec SOURCE.blend --python-exit-code 1 -P export_static.py -- OUT/patch.npz OUT/Profile.blend
python -B inspect_flow.py INPUT.npz OUT/patch.npz OUT FONT
python -B show.py APP_DIR INPUT.npz OUT/patch.npz REF TRIAL
```

The last step publishes two local viewport snapshots to a v70 inspector. Use a dedicated deployment. Teal marks the rim and orange marks its two neighbours. The Blender export retains indexed UVs, groups and a ControlCage edge attribute. Recheck materials and rigging separately before reuse.

## Interpretation

Both angle reports measure fit to the same front reference. The first uses all eligible edge segments in each pose. The paired report uses only identical cage segments whose midpoints fall in the evaluation window in both versions. Each tangent is compared to the reference field at its own projected midpoint modulo 180 degrees. Neither score verifies depth or independently validates the result. The mesh audit is local. Vertex travel along the surface and sampled distances between the surfaces measure different quantities.
