# ASR Studio 14.19

Use the v18 neutral asset generator and build this directory with the matching Qt 6.10.3, MSVC C++20 and ShaderTools. Use a fresh out-of-tree build per version. Place the trusted matching neutral asset, channels.txt and keys.txt next to the executable. Run ASRStudio.exe --test in a separate writable test deployment with a visible Vulkan window.

Ctrl+S writes a new local .asrp project. This contains local reference paths, alignment, camera, current frame, history and redo. Keep it private. Ctrl+Shift+S writes a .ya14 character without the reference gallery or history. Open accepts either. Use new filenames. After a history change, an idle timer writes a session-specific Recovery file in Characters. It does not replace manual saves. The 37 shape channels now come from the current pose, including when reading earlier files. Legacy per-key shape changes do not play back. Keep original files for legacy playback.

The native editor and host use the same static rig evaluation. Qt private headers require a matching runtime. If incremental dependency discovery fails with localized MSVC output, build a fresh directory after header changes.
