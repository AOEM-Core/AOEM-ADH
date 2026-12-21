# Studio 14.42

In the combined frontal lip view the purple curve is calculated from the current evaluated mesh. Each of 105 vertical planes intersects the two lip banks in segments. The display uses the midpoint at minimum vertical separation over a common depth interval. Red indicates negative clearance. Disconnected spans, openings wider than two model units and rotated views omit the line. This is a visual diagnostic, not a collision certificate. The --guide-review --lips test checks the pose response and writes sections.json.

The solver needs the previous studio's app/fit.npz and an aligned catalog with a frontal seam in the fourth guide. Only use the matching topology and scale. The constrained solve targets the seam midpoint and adds clearance constraints when another depth becomes limiting. Use scale 1 on an isolated copy. Use lip_verify.py OLD_APP NEW_APP on exported candidate.obj meshes for a separate section calculation at 416 interleaved positions. This shares the target annotation but does not use the solver samples. Inspect motion and intersections independently.

The static board needs fit.npz and regions.bin alongside the lipOld captures. Purple uses geometry and pink uses the lighting proxy.


Use --candidate --protect --lip-edit to start with the registered front lip study. Press G for trace modes. This requires a local annotated 03_04 record. --candidate --protect --guide-review --lips checks all four modes.

Run lip_fit.py PREVIOUS_STUDIO NEW_APP 1 on a fresh copy with NumPy and SciPy. Keep the input separate. The output folder needs a Characters subfolder. The solver updates the neutral offsets using a surface gradient penalty. The spatial support assumes the corresponding head topology and local coordinate system. Validate both fixed poses and transitions with --candidate --contacts --sweep and check_contacts.py. Inspect normal changes using quality.py.

Use --candidate --review --lips for the paired frontal and side close-ups, in separate copies named lipOld and lipNew. With Pillow installed, run guide_board.py STUDIO and seam.py STUDIO lipOld lipNew against a local aligned catalog with nose traces followed by the seam, bow and lower lip. Pink points follow the dark-to-light transition. Lighting and reference alignment affect that estimate. They do not measure lip contact.


Late blink correction is restricted to the middle of the lids. The neutral geometry is unchanged. The contact solver reuses the ordered active pair list until a new vertex moves. The UI and renderer share a synchronized one-frame cache.

Use --candidate --protect --blink --review --lid to capture a close-up at 0, -20 and +20 degrees followed by three side views. Run in separate app copies. Place the paired captures in studio/lidOld and studio/lidNew under the report folder. Run lid_guide.py REPORT OLD_APP NEW_APP after recording --candidate --contacts on both builds. The first three panels per version use a 1240 by 900 viewport, zoom 7. The orange strokes represent visible eye triangles, sampled in projection, not shading. pitch_check.py OLD_APP NEW_APP measures both eyes over 13 pitches. An optional third argument to pitch_check.py writes a local HTML chart beside lids.html. Keep raw poses, screenshots and generated reports private. In a motion-only comparison set the new fit archive's source and after arrays to the same previous neutral. Use check_contacts.py independently for intersections. Only the tested range and poses are covered.


Use --candidate --nose-edit for a local frontal close-up with both traces. Requires an annotated 03_04 reference. Use --candidate --guide-review --nose for the four-state capture test. --review --nose takes close-ups including a low angle.

ala_fit.py takes the previous studio folder, a new candidate app folder and an amplitude. Use an isolated copy as it writes fit.npz and Characters/candidate.ya14. Its spatial masks and smoothing are specific to the sample topology. Run nasal_check.py on the candidate app after --contacts --candidate --sweep. The contact check includes additional nasal lining. A regional change in orientation relative to the previous mesh is distinct from a reversal during motion relative to this candidate's own neutral. Neither test establishes full identity or anatomy. This is an experimental adjustment with mixed landmark errors.


For an annotated reference, press G in the editor to cycle both traces, reference, baseline and off. Reference coordinates are source image pixels. The immutable blue reference and orange baseline paths track the image transform independently of image opacity. They are intended for the matching calibrated camera and neutral pose. The native --candidate --guide-review test requires a local annotated catalog. It cycles G and captures all four modes.

An optional guides array in a references.json entry holds objects with title, note, reference and baseline. Each path is an array of absolute SVG-like M, L, Q or C commands, represented as arrays starting with the command letter followed by its numeric arguments. The optional local guide_board.py STUDIO_DIR comparison additionally uses a crop box and a study tuple with capture number, label, left, top and scale of the capture in reference coordinates. It reads study and app captures and writes a local HTML file containing private paths and annotations. Keep these files local.

After drawing and inspecting the traces, run chin_fit.py OLD_STUDIO NEW_APP 0.77 only with a matching study rig and a fresh app copy. This adjusts the lower neutral chin and fairs its quad neighborhood. Inspect the projected underside separately from sparse surface landmarks. They do not necessarily refer to the same point.

## Earlier motion tools

The guarded motion layer now adjusts the nasal and temporal ends independently, advances the lower lid and constrains signed area and stretch relative to the current pose before closure. Iterations and subsequent contact handling can leave residual deviations from the target bounds.

Run aperture.py --angles OLD_APP NEW_APP after the guarded motion exports. It reports bilateral projected eye exposure at six samples per unit for Blink, Closed and Blink with down gaze. Orthographic views use yaw 0, ±32 and ±60 degrees and pitch ±20 degrees. Front-only mode retains the previous eight samples per unit. Sampling does not prove exact contact.

Run strain.py PRE_CLOSURE_APP NEW_APP --all using matching topology and neutral coordinates (14.34 in the study). Columns are sample index, minimum and maximum area ratio, minimum signed projection ratio, nonpositive projection count and triangles below 40 percent area. The 36 intermediate samples cover the transitions into and out of both closure presets. Indices 26–61 follow transition order 0, 1, 10, 11. Other motions are covered separately in check_contacts.py.

Run --bench --test --candidate --protect --blink for the live closure timing test. It cycles the native blink channel over twenty frame notifications with a fixed camera. The measured frame intervals include rendering and UI activity.

## Earlier controls

With the matching study character, enable contact protection and select the native Blink or Closed preset. The optional correction samples both lid margins on the current local mesh, tapers displacement at the corners and uses an approximate depth arc followed by globe clearance and self-contact processing. It uses the study mesh scale, local axes, and preset channels 12 and 22. The general asset and transfer presets are outside this calibration. Original animation data and neutral offsets are unchanged.

Use --candidate --review --blink or --closed in fresh app copies, with and without --protect. Run --candidate --contacts --sweep for the quantitative export. With Python and NumPy, run aperture.py OLD_APP NEW_APP to compare projected globe exposure at eight samples per model unit in each axis. This evaluates the frontmost depth of the skin and eye triangles independently. It reports visible area, peak vertical extent and the central column at rest, Blink, Closed and downward Blink. Thin openings at the corners persist even when the central column has zero visible samples. Inspect triangle compression and temporal changes as well as collision counts.

## Earlier tools

In the full inspection view (F), use W to toggle the actual quad cage. Render six local captures with --review --wire in a fresh app copy without candidate.obj. Wire colors indicate neighborhoods of editable eye, nasal and lip landmarks. Interpolated colors are not anatomical boundaries.

Run lid_slice.py APP OUTPUT.json after --contacts --candidate --sweep. The first eleven samples run from rest to Blink. The last sample is the Closed preset. This intersects the skin and eye triangles with two fixed sagittal planes. The largest central uncovered interval between anterior skin segments is a projected aperture proxy in model units. A zero measurement alone cannot certify full closure, corneal clearance or a watertight seam. Both presets still have measurable openings in this study.

The new neutral adjustment uses a rasterized anterior skin surface and a Gaussian low-pass correction confined to the orbital transition (SciPy required). The held-out view script also reports horizontal residuals for the brow group.

Run orbit_fit.py OLD_STUDIO NEW_APP 1 with a matching 14.33 study folder and a separate output copy. This is a manually chosen neutral depth adjustment around the brow and upper lid in the study coordinate frame. It edits the candidate's identity offsets, preserves eye meshes and the expression basis, and requires independent contact and likeness checks. NEW_APP needs an existing Characters directory. Never point it at the source. After exporting both neutral OBJs run orbit_check.py OLD_APP NEW_APP to measure the front envelope on thirteen vertical sections per eye. Each section compares maximum skin depth at heights 32 through 50 against depth at height 15. This is a relative surface measurement in normalized model coordinates. It cannot recover bone structure from a photograph.

## Earlier contour tools

Choose a calibrated view, reset alignment, enable Error and press H to switch between horizontal and bidirectional nearest contour distances. Blue denotes subpixel distances, amber denotes one to three pixels and red denotes three pixels or more. The metrics use the source image pixel scale. Pressing H only changes the measurement. Run --candidate --heat-review for a local rear-view input test that writes two captures. --test also checks both metrics in the six study cameras.

With a v31 studio folder and a separate app copy of its matching assets, run rim_fit.py OLD_STUDIO NEW_APP. This produces a candidate character and fit.npz under NEW_APP. The compact basis, crop units and camera IDs are specific to this study. The fit moves X and Z near both ends of the ears while keeping Y and all six cameras fixed. It optimizes the active upper envelope of projected edges at sampled image rows with a soft penalty on differential displacement. Two profile cameras have no active vertices in the selected regions. Check every view independently after fitting.

Run measure_rim.py OLD_STUDIO NEW_APP for a NumPy/SciPy reconstruction independent of the interactive C++ implementation. The six columns are mean, 95th percentile and maximum of horizontal error, followed by the same statistics for bidirectional nearest distance. Compare left and right contours separately, resampling each polyline with a maximum spacing of one quarter pixel. This depends on the supplied segmentation and camera calibration. It measures the sampled outline only. Shape similarity and contact tests remain separate.

# Studio 14.31

The main white clay viewport uses a local four-ring form factor estimate plus an orthographic depth pass on the current geometry. It needs no painted map. Shift+L compares the previous light in the same viewport. Set ASR_FLAT_LIGHT=1 before startup to disable the new light for a reference capture.

For the local V4 study, copy the entire input app asset set into a new writable output folder. Run local_fit.py SOURCE_STUDIO OUTPUT_APP with Python, NumPy and SciPy. The source studio contains fit.npz and app/. The fit expects the calibrated 07_02 landmark order and 90-unit pupil distance convention of the study. It interpolates 2D residuals using a compact spatial basis and applies profile adjustments for this specific coordinate frame. Gains can be passed in brow, lid, nose, lip order. The operation writes OUTPUT_APP/fit.npz and OUTPUT_APP/Characters/candidate.ya14. Save a copy of the NPZ one level above OUTPUT_APP to use this as a future source studio. Run --review in a clean output folder to generate the unguarded OBJ. Use --contacts --sweep --candidate for paired checks. The updated checker verifies that every unguarded pose differs by the fitted identity residual only. Extra sidecars and private reference data are required and are not bundled.

# Studio 14.30

Run registry.py to generate tongue.bin matching the local asset before starting the editor. This sidecar is required for the lingual correction. A missing or mismatched file leaves tongue geometry uncorrected. In Contact mode the solver refits its dental bounding boxes, evaluates inward travel at tongue vertices and edge midpoints, then propagates a bounded correction along mesh edges. It also checks clipped projected triangles of lower facial skin against both dental arches. This assumes the supported v4 crop and its scale. The oral solver is in the editor path. Baking Blender samples preserves discrete geometry only.

Use the instructions below with a 14.29 reference and a fresh 14.30 output. For paired validation, both copies need contacts.raw and sweep.raw. Run quality.py OLD_APP NEW_APP for movement, normals and area checks. An orientation difference against an already folded reference face is distinct from a sign change across a candidate animation. The Blender copy includes Tongue, Teeth, Gums and Outer skin vertex groups. No source model is bundled.

# Studio 14.29

Contact adds localized non-adjacent exterior triangle separation after the existing globe, dental and lip projections. Broad phase is restricted to facial bounds in the 90-unit pupil coordinate frame. The narrow phase tests both face normals, edge products and coplanar boundary axes. Corrections taper to the extreme features. The oriented area projection resists foldovers relative to the incoming pose. The iteration count and per-step corrections are bounded. This is a discrete pose correction, with no continuous collision guarantee. The shared cache compares all local XYZ bytes. Geometry stays immutable in the cache. An unguarded project retains its stored settings.

Run the executable with --candidate --protect to inspect the new solver on a local asset, or toggle Contact manually. Repeat registry.py to create tongue.bin for evaluation. Run --contacts --candidate --sweep on an isolated writable copy. This produces contacts.raw and sweep.raw. Each of 24 transitions has 11 samples from t=0 through t=1, including the return to rest. Use Blender background with --factory-startup --python-exit-code 9 -P check_contacts.py -- OLD_APP NEW_APP. The independent checker rebuilds faces from the original quad array and excludes pairs sharing vertex indices. Group masks are evaluated separately for teeth, gums and tongue. Shared anatomical boundaries can produce overlaps. Counts are not penetration depths. Use contact_copy.py -- NEW_APP OUTPUT.blend with Blender for a material-free inspection copy. Each shape key is a single protected sample. Interpolating baked keys does not rerun the live solver.

# Studio 14.28

Use only with matching licensed local assets. No models or personal observations are bundled. The joint solver uses the v24 camera conventions and a v4 crop with inter-pupil distance 90. Its ear and contact windows are specific to that coordinate system. Do not assume they generalize.

1. Build a matching registry and copy the source views.json, regions.bin and candidate into an isolated app directory.
2. Run coverage.py APP SOURCE_FIT GLR_FOLDER INITIAL_CSV to generate depth-filtered residuals. Inputs are local predicted uv and sigma arrays.
3. Run joint.py SOURCE_FIT SOURCE_CHARACTER INITIAL_CSV NEW_STUDIO_FOLDER [step]. This writes fit.npz and app/Characters/candidate.ya14 to the new copy. Keep the source separate.
4. Export from that copy with --review and --contacts --candidate. Repeat coverage.py on the new fit. Run holdout.py APP GLR_FOLDER BASELINE_FIT NEW_FIT INITIAL_CSV. It uses the 02 sheet with fixed yaw and estimates translation and scale from a disjoint quarter of the landmark IDs on the baseline.
5. The optional --curve flag in the benchmark drives a mirrored upper eyelid path instead of the expression and view sweep. No physical input latency measurement is implied.

# Studio 14.27

Enable Handles. Select a signed curve in the group selector. Drag a knot to move the selection, Shift-drag for one knot, Ctrl-click to change membership, Whole to restore the chain. Smooth filters existing offsets within the selected patch with a first-order signed volume constraint. Paths are inferred on v4 topology. The cubic guide is a display interpolation. It does not guarantee curvature continuity of the deformed surface.

# Studio 14.26

Generate registry.json beside each licensed YA14.bin with Python, NumPy and SciPy using registry.py metadata.json gnm_head.npz [packed_to_original.npy]. Only matching v4 topology is supported. Source indices come from the local GLR task metadata. Regions and protective zones are inferred. Control eligibility is independent of observation visibility. Ctrl-click or box select, drag, mirror, normal, lock and add custom surface points. Projects retain custom attachments and pins.

coverage.py APP FIT_NPZ GLR_FOLDER OUTPUT_CSV tests visibility by triangle depth in six calibrated cameras. Sigma is prediction uncertainty. compare.py APP FIT_NPZ compares precomputed local patches with unit vertical motion, fixed rim and no graph setup included in timings.
# Studio 14.25

Use a fresh MSVC C++20 / Qt 6.10.3 build as in v19/studio. The v24 local asset schema is unchanged.

Alt + left drag orbits from the viewport over handles, photo alignment and sculpt strokes. Middle drag pans. Wheel zooms the camera. Shift + wheel scales the reference during alignment. Lock view captures the current camera on the next navigation gesture. Return, Esc or Ctrl+0 restores it. Ctrl+1 through Ctrl+6 select front, back, left, right, top, bottom. F opens the clean clay view.

Run --test on a writable test copy and --test --bench --candidate with optional --protect for a local candidate. A 1920 by 1080 primary target is measured for 180 frame swap notifications after 20 warmup frames. intervals.csv contains elapsed times between notifications in the editor thread. This benchmark changes expression and view. It does not measure display latency.

Design study only: https://github.com/azakhary/humanoit/tree/7c9c8984a696cb7cc65d9bc0a5bf421b79cc6da4/src/precision . The reference pairs semantic points, samples mirror locations and protects anatomical borders during smoothing. No implementation, indices or third-party assets have been imported.














For the guide board install Pillow and numpy. rim_shadow.py reads paired 1240 by 900 neutral frontal close-ups from detailOld and detailNew below the studio folder. It checks sensitivity to three intensity thresholds. The separate nose measurement uses the top of each dark patch. They are not physical measurements. The other views may retain earlier reference traces. For ala_fit.py install SciPy. The earlier nose study applies a symmetric RBF field and graph regularization with the central strip pinned.
