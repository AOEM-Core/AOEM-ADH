"""Measure the upper shadow of a nostril in paired front captures.
A lighting-dependent proxy only. Inputs are read-only, no image export.
"""
from pathlib import Path
from PIL import Image
import numpy as np
import sys

def peaks(path, threshold):
    with Image.open(path) as image:
        assert image.size==(1240,900)
        intensity=np.asarray(image)[:,:,:3].mean(2)
    points=[]
    for lo,hi in [(401,558),(686,840)]:
        y,x=np.where(intensity[441:536,lo:hi]<threshold)
        if not len(y):
            raise ValueError('no shadow at given threshold')
        points.append([float(lo+np.median(x[y<=y.min()+3])),int(y.min()+441)])
    return points

if __name__=='__main__':
    for name in ('detailOld','detailNew'):
        path=Path(sys.argv[1])/name/'clay1.png'
        for cutoff in (70,80,90):
            pair=peaks(path,cutoff)
            print(name,cutoff,pair,'horizontal separation',pair[1][0]-pair[0][0])
