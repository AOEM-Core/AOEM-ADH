from pathlib import Path
import numpy as np,csv,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v48/studio'))
from support import strips
app,out=map(Path,sys.argv[1:])
data=np.load(out/'study.npz')
mm=data['mm']
with (out/'margin.csv').open('w',newline='') as fp:
    writer=csv.writer(fp)
    writer.writerow(['version','phase','side','span_median','span_max','pair_max','max_frame_step'])
    for side,r,_ in strips(app):
        j=np.r_[1:16,-15:0]
        for name,seq in [(55,data['before']),(56,np.load(out.parent/'v56/study.npz')['after']),(57,data['after'])]:
            span=np.linalg.norm(seq[:,r[1,j]]-seq[:,r[2,j]],axis=-1)*mm
            pair=np.linalg.norm(seq[:,r[1:3,1:16]]-seq[:,r[1:3,-np.arange(1,16)]],axis=-1)*mm
            for k in range(101):
                row=[name,k,side,np.median(span[k]),span[k].max(),pair[k].max(),np.max(abs(span[k]-span[max(k-1,0)]))]
                writer.writerow(row)
                if k==100:print(np.round(row,6))
            assert np.isfinite(span).all()
            print('step',np.max(abs(np.diff(span,axis=0))))
