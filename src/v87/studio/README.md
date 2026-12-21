# Oblique lid audit
Use the v73 calibration and a closed, indexed static mesh. Run commands with fresh output paths.

    python -B track.py GUIDE CONFIG MESH tracks.jsonl 45,0 65,0 73,0 86.84,0 73,5 73,-5
    python -B material.py MESH tracks.jsonl edges.jsonl
    python -B sheet.py edges.jsonl FONT edges.png LABEL
    python -B track.py GUIDE CONFIG MESH profile.jsonl 86.84,0
    python -B detail.py MESH profile.jsonl FONT detail.png

The profile detail is specific to the negative-side near-profile framing. Angles are measured upwards from the horizontal, nasal to temporal. The projected material edge can be obscured. A connected intensity path can still switch ridges. Neither measurement represents inner lid contact. Only the original calibrated camera is scored against its guide. Other views show sensitivity to camera orientation and have different visible intervals. No geometry edits are applied.
