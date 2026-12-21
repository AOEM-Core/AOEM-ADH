# ASR Studio Live 14.64

Local read-only static mesh review using the v46 QRhi viewport. No network listener. Leave the original editor in its own directory.

Run prepare.py with an empty staging source directory outside the repository. Configure that directory with the same MSVC, Qt and Ninja settings as v46 and build the ASRStudio target. Deploy the matching Qt runtime and licensed v46 data next to the new executable. Never point the build at an existing app directory.

Run publish.py APP PROFILE_NPZ LABEL --baseline once for the original mesh. Run publish.py APP PROFILE_NPZ LABEL for each local update. The NPZ requires q, original and fit arrays with the matching loaded quad order. Use short ASCII revision labels. Packets carry a fixed label, SHA-256 of ordered quads and SHA-256 of little-endian float32 xyz. The reader checks size, hashes and finite bounds. These checks do not authenticate the source. Use trusted local files only.

Launch ASRStudio.exe. Left drag rotates, middle or right drag pans and the wheel zooms. Revisions are polled every 250 ms. The first button toggles the baseline. The second freezes updates. The camera remains independent of mesh replacement. Only a complete published snapshot appears. No edit history or project changes are written.

For a smoke test launch with --check in a disposable app directory. After test0.png appears publish a different shape. After test1.png appears restore the first shape. Verify that the central viewport changes then returns exactly in test2.png and that the camera entries match in live.log.
