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
