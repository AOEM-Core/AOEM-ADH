# Static Blender edit cage

Use a clean static profile produced by the v71 exporter, its matching dual-lid patch archive and the original coarse OBJ in face order. Keep all inputs local and supply new output filenames.

~~~text
blender -b --factory-startup --disable-autoexec PROFILE.blend --python-exit-code 1 -P edit_cage.py -- PATCH.npz ORDERED.obj NEW.blend
blender -b --factory-startup --disable-autoexec EDITED.blend --python-exit-code 1 -P edit_cage.py -- --extract PATCH.npz ORDERED.obj NEW.npz
~~~

Both commands run in separate background processes. The first file opens with EditCage active. Press Tab to enter Edit Mode, select one or more vertices and move them with G. Save edits in a separate copy. Use the Outliner visibility controls to hide EditCage and show SurfaceLines for the exact high-resolution paths. EditCage displays the straight control polygons. Only Head and the eyes participate in renders.

The control mesh has the original ordered faces. Its vertices start at the corresponding evaluated points of the closed pose. Geometry Nodes subtracts each control's stored origin, subdivides the displacement twice and samples it by point index. The original detail stays on Head. The modifier preserves the paired high-resolution contact vertices and leaves both eyes untouched. Moving a control in the Contact group can still affect adjacent unpinned skin. Use small changes and inspect for collisions.

Keep both meshes, names, transforms, modifiers and attributes intact. Only move vertices in EditCage. Changes to connectivity or order break indexed transfer. This is a static editing setup without an animation rig, collision response or volume solver. The second command reads the saved scene and exports a separate evaluated snapshot for mesh checks. It preserves the original coordinates of unchanged samples. It does not publish to an application automatically.

The exporter checks the full subdivision order in Blender 5.3, then probes the four lid grids in Edit Mode before and after saving. It checks the actual surface edge segments during edits, the response around each control, contact protection and exact reversal. Audit each edited snapshot separately before using it.
