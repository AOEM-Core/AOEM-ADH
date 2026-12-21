from pathlib import Path
import sys,numpy as np
from PIL import Image
from scipy.signal import find_peaks
from scipy.ndimage import gaussian_filter1d
ref,trial=map(Path,sys.argv[1:3])
for path in (ref,trial):
    im=np.array(Image.open(path).convert('L'),float)
    print(im.shape)
    for y in [125,145,160,665,685,700,720]:
        s=im[y,688:848]
        peak=find_peaks(gaussian_filter1d(s,2)-s,height=6,prominence=9,distance=3)[0]
        print(y,len(peak),np.round(np.median(np.diff(peak)),1),peak[:8])
