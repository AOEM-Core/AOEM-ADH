# Joint static profile and front cage fit
Add src/v74/studio to PYTHONPATH for fan and related dependencies. Use local registered captures in the same framing as the v74 fitting inputs. The anchor fixes direction families. The source supplies tangent planes, topology and positions. Only the temple mode is tested.

    python -B joint.py SOURCE DEST.npz --anchor ANCHOR --temple --front FRONT --ref SIDE --source-frame 240 398 5 --target-frame 1151 372 5.58 --strength 1.25 --weight 4 --front-gain 5

Use a fresh destination. Check v74 flow_scores.py with the same anchor and run v73 Blender audit.py before preview. The internal statistics describe fine edges and are separate from the fixed control chord test. These fitting views are not holdouts.
