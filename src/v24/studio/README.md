# ASR Studio 14.24

Build in a fresh directory using the Qt 6.10.3 and C++20 setup in v19/studio. Use the neutral generator from v18. See v22/studio for optional contact labels and v23/studio for the calibrated views schema. Private assets and calibration files are excluded.

F toggles a clean geometry-only viewport. Drag to rotate, right drag to pan, scroll to zoom, double-click or Escape to exit. --candidate loads a configured local Characters/candidate.ya14 on startup. --review requires the same local candidate and an unused candidate.obj path. Use a clean test deployment. It writes six viewport captures and exports the mesh. --test checks the editor separately.

The offline fit adds asymmetric coarse bases and localized landmark corrections. Supply views.json and a trusted YA14.bin to fit.py, with a fresh output directory. The Error display uses current triangle intersections at the calibrated scan lines. The fit is an approximation. Measure independent views and check animation before adopting any candidate.

Save new private projects with Ctrl+S, save a character with Ctrl+Shift+S. Contact is optional and defaults off. Local sculpt layers require this editor or a baked OBJ for downstream use.

## Candidate measurements

Use --contacts --candidate for the current local candidate instead of the default shape. In a writable test copy, --test --bench --candidate runs 180 measured swaps after warmup. Add --protect to enable the optional contact pass. Preset previews refresh after identity edits settle. They do not need to solve contact again for each animation tick.

register.py takes the original view configuration, the first fit NPZ and a new output JSON. It estimates bounded translations for views previously excluded from the solve, sampling every fifth contour row. The other rows measure alignment sensitivity only. If calibrated views are subsequently included in fitting, report them as fit views and reserve separate evidence for evaluation.
