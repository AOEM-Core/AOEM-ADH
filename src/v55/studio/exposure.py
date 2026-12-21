from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
from calibrate import matrix
lib.w,lib.h=1400,920
rate=6
with (trial/'exposure.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','phase','yaw','pitch','globe_pixels','blocked_only_by_socket'])
    for version in [54,55]:
        seq=np.load(trial.parent/('v%d'%version)/'study.npz')['after']
        for yaw,pitch in [(y,p) for y in (-75,-45,0,45,75) for p in (-20,0,20)]:
            R=matrix(yaw,pitch,0)
            for phase in [0,100]:
                a=seq[phase]@R.T
                a[:,:2]=a[:,:2]*rate+[700,460]
                eye_depth=lib.depth(a,F[globe])
                exposed=eye_depth>lib.depth(a,F[skin])
                visible=exposed&(eye_depth>lib.depth(a,F[socket]))
                writer.writerow([version,phase,yaw,pitch,visible.sum(),exposed.sum()-visible.sum()])
                if phase==100 and visible.any():print(version,yaw,pitch,visible.sum())
