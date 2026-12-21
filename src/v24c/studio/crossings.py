"""Blender, background. Arguments: fit.npz, boolean region.npy, output.npy.
Only emit pairs of non-adjacent intersecting faces inside a chosen surface.
"""
from mathutils.bvhtree import BVHTree
from pathlib import Path
import numpy as np
import sys

def pairs(v,f,roi):
    tree=BVHTree.FromPolygons(v.tolist(),f.tolist(),all_triangles=True)
    hits=[(i,j) for i,j in tree.overlap(tree)
          if i<j and set(f[i]).isdisjoint(f[j]) and (roi[f[i]].any() or roi[f[j]].any())]
    return f[np.asarray(hits,dtype=int).reshape(-1,2)]

if __name__=='__main__':
    path,mask,dst=map(Path,sys.argv[sys.argv.index('--')+1:])
    z=np.load(path)
    hits=pairs(z['after'],z['faces'],np.load(mask))
    print('local crossings',len(hits))
    with dst.open('xb') as file:
        np.save(file,hits)
