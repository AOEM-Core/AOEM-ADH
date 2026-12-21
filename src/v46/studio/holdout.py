"""Evaluate unused view sheets. Register each camera on sparse controls of the baseline only."""
from pathlib import Path
import sys,csv,json,numpy as np
root,folder,baseline,fit,csvfile=map(Path,sys.argv[1:])
reg=json.loads((root/'registry.json').read_text())['points'][:729]
ids=np.array([r['packed'] for r in reg])
views=json.loads((root/'views.json').read_text())['views']
obs=list(csv.DictReader(csvfile.open()))
b,v=[np.load(s)['after'] for s in [baseline,fit]]
for key in sorted(k for k in views if k.startswith('07_') and k!='07_05'):
    pred=np.load(next(folder.glob('02_'+key[-2:]+'*.glr.npz')))
    uv=pred['uv'];sig=pred['sigma'].ravel()
    ok=np.array([r['visible']=='1' and r['editable']=='1' and r['group']!='tongue' for r in obs if r['view']==key])&(sig<4)
    calib=ok&(np.arange(len(ids))%4==0)
    check=ok&~calib
    assert calib.sum()>12 and check.sum()>40
    angle=np.radians(views[key]['camera'][3])
    proj=np.array([[np.cos(angle),0,np.sin(angle)],[0,-1,0]]).T
    a=b[ids]@proj
    def block(p):return np.concatenate((p[:,:,None],np.broadcast_to(np.eye(2),(len(p),2,2))),2)
    w=calib.astype(float)
    for _ in range(6):
        M=block(a);W=np.sqrt(w)[:,None,None]
        params=np.linalg.lstsq((M*W).reshape(-1,3),(uv*W[:,:,0]).ravel(),rcond=None)[0]
        w=calib/np.maximum(1,np.linalg.norm(M@params-uv,axis=1)/4)
    print(key.replace('07_','02_'),calib.sum(),check.sum(),params.round(3))
    region=check&np.array([r['group']=='brows' for r in reg])
    # Same spatial subset in both evaluations, selected in the baseline only.
    x,y,z=b[ids].T
    nasal=check&(abs(x)<36)&(y<-38)&(y>-78)&(z>11)
    lips=check&np.array([r['group']=='lips' for r in reg])
    for obj in (b,v):
        if lips.any():
            delta=block(obj[ids[lips]]@proj)@params-uv[lips]
            lengths=np.linalg.norm(delta,axis=1)
            print('lips n mean p95 max',len(lengths),np.round([lengths.mean(),np.percentile(lengths,95),lengths.max()],3))
        if nasal.any():
            delta=block(obj[ids[nasal]]@proj)@params-uv[nasal]
            lengths=np.linalg.norm(delta,axis=1)
            print('nasal n mean p95 max',len(lengths),np.round([lengths.mean(),np.percentile(lengths,95),lengths.max()],3))
        if region.any():
            local=np.abs((block(obj[ids[region]]@proj)@params-uv[region])[:,0])
            print('brow x',len(local),round(local.mean(),3),round(local.max(),3))
        errors=np.linalg.norm(block(obj[ids[check]]@proj)@params-uv[check],axis=1)
        print('mean p95 max',np.round([errors.mean(),np.percentile(errors,95),errors.max()],3))
