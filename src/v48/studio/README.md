# Studio 14.48 | Globe placement audit

Research snapshot, appearance acceptance pending. The experimental response predates the placement freeze. The audit reads evaluated meshes and never changes the eye transform. Source only. Supply your own compatible mesh packs, charts, scene files, observations, measurement script, fonts and local brand assets.

## Inputs

Use the Qt 6.10.3 CMake/Ninja Release configuration from 14.46. Start with an independent copy of the matching 46 pack including socket.json. Run response.py APP46 APP47 APP48 on the two existing dense exports. Launch with --candidate --protect or export with --candidate --contacts --dense-blink --sweep. Existing exports suffice for placement analysis.

Use a fresh WORK directory. Run Blender in background with factory settings and --disable-autoexec. With each trusted metric reference scene loaded, run -P reference_blink.py -- WORK/D87.npz or WORK/V13.npz respectively. Verify object ordering and units before use. For the measurement step run -P run_measure.py -- TRUSTED_SCRIPT WORK APP46 MAPPING MODEL once with the three-frame study scene and once with the empty factory scene. Review the supplied Python script first, as runpy executes it. The external script must write estimated_center_world and scleral_radius to the indicated JSON path. Reject incomplete shells. MAPPING is a packed vertex selection array and MODEL is the matching source NPZ.

## Review

Use Python with NumPy, SciPy and Pillow. COMMON stands for the five arguments APP48 MAPPING MODEL OUTPUT_DIR CJK_FONT.

- panels.py COMMON WORK APP46/dense.raw generates bilateral three-phase mesh cuts.
- engineering.py COMMON WORK APP46/dense.raw V13_FIT_NPZ generates landmark comparisons and thickness probes.
- placement.py COMMON WORK APP46/dense.raw checks posterior sphere sensitivity and exports wrap distances.
- depth_check.py APP46 MAPPING MODEL OBSERVATIONS CSV tests conditional sensitivity with fixed cameras.
- material.py COMMON APP46 tracks local finite patches. sections.py, boards.py, full.py and visibility.py take COMMON.
- Check freeze.py APP46 APP48 and temporal.py APP46 APP48. In factory Blender run check_contacts.py -- APP46 APP48 --dense-blink and socket_audit.py -- APP48 MAPPING MODEL APP48/contacts.raw APP48/sweep.raw APP48/dense.raw. Use blink_copy.py -- APP48 NEW.blend to inspect five sampled poses.

Origin for landmark CSV is the nose tip. Positive axes point to character left, up and forward. Each reference is scaled by its own nose-to-crown height for projection. Packed units lack verified physical dimensions. Surface extrema approximate landmarks. Central cut contact uses a 0.01 packed unit tolerance. A missing normal ray hit is undefined. Ring distances, normal lengths and capped patch volumes represent different quantities. None certifies tissue volume or anatomical correctness.
