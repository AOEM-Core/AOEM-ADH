"""Infer a virtual landmark displacement from non-profile views. Never change a vertex."""
from calibrate import *

def main(app,base,sel,out):
    v,skin,ball,g,groups,ids=load(app,base,sel)
    allcam=json.loads((out/'cameras.json').read_text())
    profiles=json.loads((out/'profile.json').read_text())
    obs={k:(uv,sig) for k,start,uv,sig in inputs(app,base,out)}
    lines=list(csv.DictReader((out/'profile.csv').open()))
    scale=json.loads((out/'scale.json').read_text())['model_mm_per_u']
    with (out/'triangulation.csv').open('w',newline='') as f,(out/'transfer.csv').open('w',newline='') as h:
        w=csv.writer(f);test=csv.writer(h)
        w.writerow('side fit mode dx_u dy_u dz_u dz_model_mm train_before_rms_u train_after_rms_u condition'.split())
        test.writerow('side fit mode view ring_before_px ring_after_px front_edge_before_px front_edge_after_px'.split())
        for side,sign in [('L',1),('R',-1)]:
            reg=(groups=='globe')&(v[ids,0]*sign>0)
            assert reg.sum()==8
            ready={k for k in obs if np.max(obs[k][1][reg])<4}
            for page in ('07','02','pooled'):
                keys=[k for k in obs if k in ready and k[-2:] in ('01','02','03') and k[:2] in ({'02','07'} if page=='pooled' else {page})]
                assert len(keys)==(6 if page=='pooled' else 3)
                assert not any(k in profiles or k.startswith('01_') for k in keys)
                for mode in ['prior','free']+['omit_'+region for region in ('ears','cheeks','nose','jaw','lips','skull')]:
                    def pair(k,cam):
                        P=project(np.eye(3),cam)[:,:2]-cam[:2]
                        # Centroid of the same eight ring markers in every view, never the apex.
                        error=project(v[ids[reg]],cam)[:,:2].mean(0)-obs[k][0][reg].mean(0)
                        return P.T/cam[2],error/cam[2]
                    def camera(k):
                        data=allcam[k]
                        return data['omit'][mode[5:]] if mode.startswith('omit_') else data['cameras'][mode]
                    if any(mode.startswith('omit_') and mode[5:] not in allcam[k]['omit'] for k in keys):continue
                    A,b=map(np.concatenate,zip(*(pair(k,camera(k)) for k in keys)))
                    t,res,rank,s=np.linalg.lstsq(A,-b,rcond=None)
                    assert rank==3
                    rms=lambda x:np.sqrt(np.sum(x*x)/len(keys))
                    w.writerow([side,page,mode,*t,t[2]*scale,rms(b),rms(A@t+b),s[0]/s[-1]])
                    if page=='pooled' and mode=='free':print(side,keys,t,'dz model mm',t[2]*scale)
                    for k in ['01_01',*profiles]:
                        if k not in ready:continue
                        if k in profiles:
                            if sign*profiles[k]['cameras']['prior'][3]>0:continue
                            how='prior' if mode=='prior' else 'joint'
                            cam=profiles[k]['cameras'][how]
                        else:cam=allcam[k]['cameras']['prior' if mode=='prior' else 'free']
                        P,e=pair(k,cam)
                        edge,shift='',''
                        if k in profiles:
                            row=next(r for r in lines if r['view']==k and r['mode']==how)
                            if row['visible_dx_forward']:
                                edge=float(row['visible_dx_forward'])
                                # Translation of the projection only. Visibility is held fixed.
                                shift=edge-sign*(P@t)[0]*cam[2]
                        test.writerow([side,page,mode,k,np.linalg.norm(e)*cam[2],np.linalg.norm(e+P@t)*cam[2],edge,shift])

if __name__=='__main__':main(*map(Path,sys.argv[1:]))
