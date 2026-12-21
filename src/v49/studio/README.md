# V14.49 | Fixed-geometry orbital calibration

This research build adds a read-only measurement pipeline and local review template. It consumes native exports from 46 and 48. It produces neither identity corrections nor blink parameters. Assets, annotations, model weights and generated layers are excluded.

## Reproduction

Use a fresh output directory OUT. Run Python with assertions enabled, NumPy, SciPy and Pillow. The local GLR prediction step uses the matching GNM Python installation and offline v4 weights. Keep the v48 studio module layout for mesh slicing. APP and APP48 denote the matching 46 and 48 folders with YA14.bin, regions.bin, socket.json, registry.json, references.json, contacts.raw and dense.raw. BASE contains the GNM resources and matching per-view GLR observations. SEL is the packed source index array. SECTIONS refers to the preceding landmarks, wrap, thickness and placement CSVs. REFS is the local Views tree.

1. Run observe.py BASE/glr-v4 REFS OUT on the two primary views. The three top crops are repeat measurements of one image.
2. Run scale.py --model BASE/gnm-v4/gnm_head.npz --head ORIGINAL_HEAD_NPZ --sel SEL --collision LOCAL_EYEBALL_COLLISION_PY --app46 APP --app48 APP48 --sections SECTIONS --csv OUT/metric.csv --report OUT/scale.json. The matching official marker definitions are parsed as literal data. Native reconstructed positions and binary pack must match. Scale is model millimetres only.
3. COMMON stands for APP BASE SEL OUT. Run calibrate.py COMMON. Supply local OUT/windows.json with a mapping from each profile key to [near ocular boundary x, eye middle row, start of lower face, end of lower face], in original pixel indices. The luminance scan is specific to these contrast conditions. Inspect the measured edges.
4. Run profile_audit.py COMMON REFS, triangulate.py COMMON, then clearance.py COMMON. Use Blender background factory startup with autoexec disabled and --python-exit-code 1 -P bracket.py -- COMMON. NumPy and Blender independently test triangle contact. The Blender check builds transient BVH inputs without authoring any scene geometry.
5. Run board.py APP SEL BASE/gnm-v4/gnm_head.npz OUT CJK_FONT PREVIOUS_WORK APP/dense.raw REFS. PREVIOUS_WORK is the preceding local measurement directory. Keep REFS and OUT on the same drive. Copy review.html into OUT. Run verify.py OUT APP APP48 SECTIONS. The template uses the original local images and generated layers.js without a network service.

## Interpretation

- Cameras use scaled orthographic projection with the character's positive Z pointing forward. The calibration excludes eyes, globes, brows and the immediate orbital area. One in four remaining marker IDs is held out. The free camera removes training points occluded after refitting. Profiles also use alternating rows of the lower face. Session-specific camera estimates can absorb identity errors.
- Triangulation fits one translation to eight corresponding ring markers per eye using frontal and oblique views on sheets 02 and 07. Profile and sheet 01 eye observations stay out of this solve. Other production stages have seen these references. GLR outputs may include occluded or inferred markers. The observation shift is not a prescription for translating the eye.
- Profile scan lines test the visible near eye against skin and socket depth. The target is an intensity edge. Refraction, lighting and occlusion can separate that edge from the corneal apex. Transfer numbers shift projected points analytically, keeping visibility fixed.
- Clearance measures the first triangle contact along forward or virtual displacement directions separately for 101 frozen poses. This is a sampled geometry bound with no safety margin or soft tissue response. Positive clearance alone cannot establish anatomical quality.
