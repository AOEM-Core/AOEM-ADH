# Paired corner turns
Static local experiment for the indexed closed pose. Parameters including the side weights are specific to the fitted cage.

    python -B lids.py INPUT.npz NEW.npz 1

Inspect full projected margins, especially the last four edges. Use v74 unfold.scan on both diagonals, v73 audit on the original parent and v74 readback on the exported file. Recheck front_arc, visible_side and v80 distances. The corner field changes the skin-to-globe distance. No animation or independent validation is implied.
