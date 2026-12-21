# V14.50 | Coupled orbital placement sensitivity

Offline identity experiments on evaluated 46 samples. No native editor or blink solver changes. Requires local inputs from 49, its Python dependencies, and a new output folder OUT.

- Run perspective.py APP BASE SEL PREVIOUS OUT, then module_test.py with the same arguments. PREVIOUS is the 49 output directory. APP, BASE and SEL are the 49 inputs.
- Use background factory Blender with autoexec disabled and --python-exit-code 1. Run -P copy_study.py -- OUT and -P zones.py -- APP BASE SEL OUT. Preserve existing copies. The shape key at index 1 translates the orbital assembly in model millimetres. Frames 1 through 5 are sampled poses. Interpolated keyframes are unverified.
- Run compare.py with the 49 board.py arguments followed by OUT. Original views are used by the earlier observation stage only.

Projection distance zero denotes orthographic. Nonzero distances are sensitivity settings measured from the nominal cranial pivot. Fitted landmark centroid translations use only frontal and oblique views on sheets 02 and 07. Markers can be inferred through occlusions. Projection trials are analytical. Geometry trials use bilateral Z offsets with a rigid eye and lid core and a graph distance transition to protected anchors, over frozen sampled animation. Report equal-weight regional centroid errors, triangle distortion and new intersections independently. None establishes true subject dimensions, a safe shift or acceptance.
