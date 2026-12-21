"""Neutral geometry only. Inputs and calibrated camera tables are local."""
from pathlib import Path
import sys,numpy as np,csv,json
from PIL import Image,ImageDraw,ImageFont
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera,load,inputs,visible,matrix
app,sel,model,old,font,_,_,refs,dest=map(Path,sys.argv[1:10])
base=model.parent.parent
v46,face,eye,g,group,ids=load(app,base,sel)
mm=json.loads((old/'scale.json').read_text())['model_mm_per_u']
study=np.load(dest.parent/'v60/study.npz')
v=study['after'][0]
q=study['q']
f=study['f']
cams={r['view']:np.array([float(r[k]) for k in ['cx','cy','scale','yaw','pitch','roll']]) for r in csv.DictReader((dest.parent/'v50/camera.csv').open()) if float(r['mm'])==2000}
def proj(a,k):return camera(a,cams[k],mm/2000)
obs={}
for key,_,uv,sig in inputs(app,base,old):
    p=proj(v,key)
    ok=(ids>=0)&(sig<4)&visible(p,face,ids)
    obs[key]=uv,ok

def silhouette(a):
    key='07_02'
    ref=np.array(Image.open(next(refs.glob('*/'+key+'_*.png'))).convert('RGB'),float)
    p=proj(a,key)
    out=[]
    for y in range(321,365,4):
        r=np.flatnonzero(ref[y,:,0]>ref[y,:,2]+2)
        tris=p[face]
        left=tris.reshape(-1,3)
        right=np.roll(tris,1,axis=1).reshape(-1,3)
        keep=(left[:,1]>y)!=(right[:,1]>y)
        l,h=left[keep],right[keep]
        xs=l[:,0]+(y-l[:,1])*(h[:,0]-l[:,0])/(h[:,1]-l[:,1])
        out.append([y,r[0],xs.min(),r[-1],xs.max()])
    return np.array(out)
print(silhouette(v).round(1))
