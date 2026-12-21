from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
prev=np.load(trial.parent/'v57/study.npz')
seq=prev['after']
rings=list(strips(root))
result=np.load(trial/'study.npz')['after']
def front(seg,y):
    a,b=seg.transpose(1,0,2)
    take=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[take],b[take]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))
with (trial/'midpoints.csv').open('w',newline='') as fp:
    w=csv.writer(fp)
    w.writerow(['version','side','column','half_window_mm','inset_mm'])
    for version,a in [(57,seq[-1]),(58,result[-1])]:
        for side,r,_ in rings:
            for half in [3.,6.]:
                vals=[]
                for j in range(5,13):
                    x,y,z=(a[r[2,j]]+a[r[2,j+1]])/2
                    seg=cross(a,F[skin],x)
                    offset=(.5*(front(seg,y-half)+front(seg,y+half))-z)*mm
                    vals.append(offset)
                    w.writerow([version,side,j,half*mm,offset])
                print(version,side,half,np.round([np.mean(vals),np.max(vals)],3))
