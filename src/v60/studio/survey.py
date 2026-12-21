from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v49/studio'))
from board import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera
trial=Path(sys.argv[9])
prev=np.load(trial.parent/'v59/study.npz')
seq=prev['after']
rings=list(strips(root))
def front(seg,y):
    a,b=seg.transpose(1,0,2)
    take=(a[:,1]>y)!=(b[:,1]>y)
    a,b=a[take],b[take]
    return max(a[:,2]+(b[:,2]-a[:,2])*(y-a[:,1])/(b[:,1]-a[:,1]))

result=np.load(trial/'study.npz')['after']
for v in [seq,result]:
    for side,r,_ in rings:
        a=v[-1]
        p=a[r[2,5:14]]
        def sag(x,y,d):
            h=cross(a,F[skin],x)
            return (front(h,y)-.5*(front(h,y+d)+front(h,y-d)))*mm
        print('center',side,sag(44.44 if side>0 else -45.29,1.29 if side>0 else .59,8))
        print('rim',np.round([sag(x,y,10) for x,y,z in p],2))
        print('width',np.round((p[:,2]-a[r[1,5:14],2])*mm,2))
with (trial/'checks.csv').open('w',newline='') as fp:
    wri=csv.writer(fp)
    wri.writerow(['version','side','station','x','y','sag_mm','width_mm'])
    for ver,v in [(59,seq),(60,result)]:
        vals=[]
        for s,r,_ in rings:
            a=v[-1]
            edge=a[r[2,5:14]]
            back=a[r[1,5:14]]
            for j in range(8):
                x,y,z=edge[j:j+2].mean(0)
                val=sag(x,y,9)
                vals.append(val)
                wri.writerow([ver,s,j+5.5,x,y,val,mm*(z-back[j:j+2,2].mean())])
        print(ver,'mean depression and worst',np.maximum(-np.array(vals),0).mean(),-min(vals))
        print('peak frame displacement/second difference',*[mm*np.linalg.norm(np.diff(v,axis=0,n=k),axis=2).max() for k in (1,2)])
