# Static scalp and wire inspection

An experimental branch for comparing an existing high-density control mesh to a six-view reference. Keep assets outside the source tree. Changes concern the cap and posterior surface only. Retained vertices must be bit-identical. The density transition across the forehead remains visible. Use the existing control mesh if a change of connectivity is inappropriate. No animation, skin weights or UV transfer.

## Local reproduction

Use a new OUT directory with the sibling v68/patch.npz baseline. This experiment requires its original mesh order, local v24/joint.json, v49/camera.csv and locked reference views. Refer to live_README.md for the standalone viewer. Python uses NumPy, SciPy and Pillow. Run from this directory and resolve all placeholders to paths on the local machine.

```text
python -B dome.py OUT
python -B fit_scalp.py VIEWS OUT
python -B check_shape.py VIEWS BASE_NPZ OUT/patch.npz OUT/check
python -B six.py OUT
python -B ../../v68/studio/density.py REFERENCE_PNG OUT/six.png
python -B compare.py REFERENCE_PNG OUT
blender -b --factory-startup --disable-autoexec --python-exit-code 1 -P export.py -- OUT
```

The comparison page refers to local images by path. Do not publish the page or measurement tables. For a separate reference mesh with evaluated control paths use six.py OUT --input FILE.npz. The optional extra array holds triangle indices and cage holds actual subdivided edge pairs. Use --clay to omit the wire overlay. The rasterizer is a diagnostic approximation. The reference cameras on this sheet have not been registered to subpixel precision.

The 07 group contains fit inputs. The 02 profile measurements only check regression for this experiment. Virtual views compare against a previous mesh. Self-intersection counts are BVH triangle-pair diagnostics and include pre-existing contacts. They do not certify a clean or anatomically validated mesh.
