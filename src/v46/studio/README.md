# Studio 14.46 — guarded eyelid study

Appearance review pending. The guarded candidate needs a local socket chart. The unguarded path remains available. No private meshes, model data, maps or reference images are distributed.

1. Run socket_map.py APP PACKED_MAPPING MODEL on an independent matching pack before launching with --candidate --protect. Chart data is topology-specific. Build with the supplied Qt CMake project.
2. Export via --candidate --contacts --sweep --dense-blink. Run freeze.py PREVIOUS APP and aperture.py --angles APP.
3. In factory Blender run check_contacts.py -- PREVIOUS APP --dense-blink and socket_audit.py -- APP PACKED_MAPPING MODEL CONTACTS_RAW SWEEP_RAW DENSE_RAW. Use blink_copy.py -- APP OUTPUT.blend for exact samples at frames 1 through 5.
4. Run sections.py, boards.py and visibility.py each with APP PACKED_MAPPING MODEL OUTPUT_DIR CJK_FONT. NumPy and Pillow required. Cut contours follow mesh intersections. Top and bottom are clipping boundaries. Distances are in study units. The axial thickness probe follows a changing height and cannot measure material thinning. Contact uses a small positive tolerance. Test visibility and intersection separately.

The socket surface closes posteriorly. It is a modeling envelope, not an anatomical segmentation. The 24-entry cache accelerates repeated poses. Report uncached timings separately.
