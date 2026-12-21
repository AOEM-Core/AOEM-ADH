from PIL import Image
from pathlib import Path
import numpy as np
from scipy.ndimage import gaussian_filter
import json, os

def sample(photo):
    # Normalize each eyelid from medial to lateral using the visible canthi.
    # Positive image height points upward. Pool both sides after mirroring.
    a=np.asarray(Image.open(photo).convert('L'),float)
    config=json.loads(Path(os.environ["ADH_FLOW_CONFIG"]).read_text(encoding="utf-8-sig"))
    if a.shape!=tuple(config["shape"]):
        raise ValueError("Crop must match the calibrated image dimensions")
    split=config["split"]
    lo,lw=config["left"]
    ro,rw=config["right"]
    bottom,height=config["vertical"]
    if not (0 < lo < split < ro < a.shape[1] and min(lw,rw,height)>0):
        raise ValueError("Check the front crop landmarks")
    b=gaussian_filter(a,1.)
    gy,gx=np.gradient(b)
    d=np.hypot(gx,gy)
    y,x=np.indices(a.shape)
    right=x>split
    dx=gx*np.where(right,1,-1)
    # The tangent direction of a dark line is perpendicular to its gradient.
    X=np.where(right,(x-ro)/rw,(lo-x)/lw)
    Y=(bottom-y)/height
    result=[]
    for normal,tangent in ((gy,dx),(dx,gy)):
        slope=np.divide(tangent,normal,out=np.zeros_like(d),where=normal!=0)
        keep=(abs(slope)<.75)&(d>4)&(Y>.105)&(Y<.71)
        table=[]
        for yc in (.16,.30,.46,.60):
            band=[]
            for xc in (.15,.32,.50,.68,.85):
                mask=keep&(abs(X-xc)<.125)&(abs(Y-yc)<.11)
                v=slope[mask]
                if len(v)<12: raise ValueError("No local support for direction")
                band.append(np.median(v))
            table.append(band)
        result.append(table)
    return np.array(result)
