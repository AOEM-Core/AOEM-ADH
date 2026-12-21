"""Globe fit sensitivity and measurements at the owner's fitted centers."""
from panels import *
with (out/'placement.csv').open('w',newline='') as fp,(out/'wrap.csv').open('w',newline='') as fw:
    w1,w2=csv.writer(fp),csv.writer(fw)
    w1.writerow('version side unit count radius protrusion median_abs p95_abs rear_fit_radius rear_minus_center_x rear_minus_center_y rear_minus_center_z'.split())
    w2.writerow('version side blink upper_gap lower_gap minimum_separation band_separation band_width eye_pen lid_pen'.split())
    for side,tag in [(1,'L'),(-1,'R')]:
        for name,seq in [('V13',None),('V14.46',old),('V14.48',frames[::2])]:
            legacy=seq is None
            if legacy:
                p=np.load(assets/'V13.npz')['v2_0' if side>0 else 'v1_0'].astype(float)
            else:
                ids=g['eye_exteriors']&(seq[0,:,0]*side>0)
                p=seq[0,ids]
                assert np.all(seq[:,ids]==p) and np.array_equal(p,old[0,ids])
            fit=json.loads((assets/(('V13' if legacy else 'V46')+tag+'.json')).read_text())
            c=np.array(fit['estimated_center_world'])
            r=fit['scleral_radius']
            rear=p[p[:,2]<c[2]]
            c2=center(rear)
            residual=np.abs(np.linalg.norm(p-c,axis=1)-r)
            w1.writerow([name,tag,'mm' if legacy else 'u',len(p),r,p[:,2].max()-c[2]-r,*np.percentile(residual,[50,95]),np.linalg.norm(rear-c2,axis=1).mean(),*(c2-c)])
            if not legacy:
                for t,v in enumerate(seq):
                    q=measure(v,c[0])[2]
                    w2.writerow([name,tag,50*t,q[2],q[5],*q[6:]])
