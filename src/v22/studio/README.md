# ASR Studio 14.22

Build in a fresh directory using the v19/studio instructions. The sculpt layer and local project shortcuts are unchanged from v21/studio. The optional Contact switch uses model-space projected separation and bounded soft propagation. It does not simulate muscles or guarantee nonpenetration.

In a writable deployment beside the matching neutral YA14.bin, run Python labels.py with the original template NPZ. The resulting regions.bin is tied to that exact local asset digest. For custom packed indices pass a second path to the corresponding NPY. Start Studio after generating labels. Use Contact at the bottom left for comparison. Leave it off when recording raw solver measurements.

For diagnostics run ASRStudio.exe --contacts in a test copy, then Blender in background with --factory-startup --disable-autoexec --python-exit-code 1 -P verify.py -- template.npz and optional index NPY. These test commands replace contacts.raw and contacts.csv in the test deployment. Even rows are uncorrected, odd rows corrected. The last two pairs combine down gaze with blink and an open vowel with partial U. Do not publish local output files.
