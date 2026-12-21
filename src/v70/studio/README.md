# Control cage and static sections

This inspector traces the coarse cage on its evaluated two-level subdivision. It checks the ordered polygons of the rest cage against an original OBJ with positive, one-based face indices. Every path must follow four real edges in the subdivided mesh. Both eyes retain their original triangles. The scene must have metric units and use Blender X for right, Z for up and -Y for forward.

## Extraction

Use a trusted local scene and a new output file. The comparison archive supplies display units and a tip registration point. World coordinates in model millimetres are stored separately. Use evaluated geometry for each pose. No scene is saved.

```text
blender -b --factory-startup --disable-autoexec SOURCE.blend --python-exit-code 1 -P extract_cage.py -- ORIGINAL.obj SCALE_REFERENCE.npz NEW.npz FRAME CONTROL_OBJECT HEAD_OBJECT EYE_A EYE_B
```

See [Live build and controls](live_README.md) for ASRQUAD2 and the standalone inspector. A source checkout contains no personal assets or snapshots.

## Optional comparison of two branches

The diagnostic expects local v68 and v69 patch archives beneath ROOT, a v46 inspector directory APP containing YA14.bin, and the two outputs wrap13.npz and wrap13-open.npz in OUT. Use a fresh directory. NumPy and Pillow are required.

```text
python -B section.py ROOT APP OUT
python -B plot_sections.py OUT FONT
```

The fit uses the posterior half of each globe. Sections at the sphere centre and the midline have distinct lateral coordinates. Registration uses the leading point of the head. An axial skin-to-eye offset includes empty space. Independent inner and outer lid surfaces are required for tissue thickness.
