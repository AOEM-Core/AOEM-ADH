# Studio 14.25

Use a fresh MSVC C++20 / Qt 6.10.3 build as in v19/studio. The v24 local asset schema is unchanged.

Alt + left drag orbits from the viewport over handles, photo alignment and sculpt strokes. Middle drag pans. Wheel zooms the camera. Shift + wheel scales the reference during alignment. Lock view captures the current camera on the next navigation gesture. Return, Esc or Ctrl+0 restores it. Ctrl+1 through Ctrl+6 select front, back, left, right, top, bottom. F opens the clean clay view.

Run --test on a writable test copy and --test --bench --candidate with optional --protect for a local candidate. A 1920 by 1080 primary target is measured for 180 frame swap notifications after 20 warmup frames. intervals.csv contains elapsed times between notifications in the editor thread. This benchmark changes expression and view. It does not measure display latency.

Design study only: https://github.com/azakhary/humanoit/tree/7c9c8984a696cb7cc65d9bc0a5bf421b79cc6da4/src/precision . The reference pairs semantic points, samples mirror locations and protects anatomical borders during smoothing. No implementation, indices or third-party assets have been imported.
