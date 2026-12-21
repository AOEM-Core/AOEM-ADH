# Dual projection static rim fit
Use the registered closed snapshot and matching v74 frontal and v73 side calibration. Write only to fresh paths.

    python -B balanced.py INPUT.npz OUTPUT.npz FRONT SIDE CONFIG 3.8
    python -B compare.py PREVIOUS.jsonl RESULT.jsonl FONT CHART.png OLD_LABEL NEW_LABEL

Use v87 track and material at 73,0 to obtain each comparison file. Compare both frontal and side projections. This solver retains the central minimum and does not guarantee that a rising segment can be made descending. Run the v73 audit, v74 readback and v86 distance checks before display. This is a static fit with no independent likeness claim.
