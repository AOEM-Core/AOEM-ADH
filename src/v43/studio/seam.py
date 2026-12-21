"""Read-only lip seam proxy from a registered native clay capture."""
from pathlib import Path
from PIL import Image
import numpy as np
import sys

def scan(path):
    with Image.open(path) as image:
        assert image.size==(1240,900)
        lum=np.asarray(image)[:,:,:3].mean(axis=2)
    # Local dark-to-light edge, independent of reference y coordinates.
    out=[]
    for x in range(330,918,4):
        stripe=lum[392:550,x-2:x+3].mean(1)
        diff=stripe[5:]-stripe[:-5]
        if diff.max()>8:
            out.append([x,float(diff.argmax()+394.5)])
    return np.array(out)

def curve(commands):
    pts=[]
    for command,*values in commands:
        if command=='M':
            point=np.array(values,float)
            continue
        controls=np.vstack((point,np.reshape(values,(-1,2))))
        t=np.linspace(0,1,101)[:,None,None]
        while controls.shape[-2]>1:
            controls=controls[...,1:,:]*t+controls[...,:-1,:]*(1-t)
        pts.extend(controls[:,0,:])
        point=pts[-1]
    return np.array(pts)

if __name__=='__main__':
    import json
    root=Path(sys.argv[1])
    ref=next(f for f in json.loads((root/'app/references.json').read_text(encoding='utf8')) if f['key']=='03_04')
    _,_,x,y,s=ref['study']
    target=curve(ref['guides'][3]['reference'])
    for name in sys.argv[2:]:
        pts=scan(root/name/'clay1.png')*s+[x,y]
        delta=pts[:,1]-np.interp(pts[:,0],*target.T)
        print(name,len(pts),'signed mean, MAE, p95, max',np.round([delta.mean(),abs(delta).mean(),np.percentile(abs(delta),95),abs(delta).max()],3))
