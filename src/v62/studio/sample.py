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

from scipy.interpolate import griddata
x,y,z=v.T
use=(z>-40)&(abs(x)<111)&(y>-144)&(y<90)&~g['eyes']&~g['eye_sockets']
X,Y=np.meshgrid(np.arange(0,101,10),np.arange(60,-131,-10))
print(np.c_[Y[:,0],np.nan_to_num(griddata(v[use,:2],z[use],(X,Y)),nan=-99)].round(0).astype(int))
