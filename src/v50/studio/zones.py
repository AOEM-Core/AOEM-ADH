import numpy as np,sys,csv
from pathlib import Path
from mathutils.bvhtree import BVHTree
app,base,sel,out=map(Path,sys.argv[-4:])
m=np.load(base/'gnm-v4/gnm_head.npz')
g=dict(zip(m['vertex_group_names'],m['vertex_groups'][:,np.load(sel)]>.5))
a=np.load(out/'sweep.npz')
seq,f,w=a['v'],a['f'],a['weight']
def region(k):
    for name in ['eye_interiors','eye_exteriors','eyes','eye_sockets','teeth','tongue','skin_exterior']:
        if g[name][f[k]].any():return name
    return 'other'
labels=list(map(region,range(len(f))))
from collections import Counter
with (out/'zones.csv').open('w',newline='') as fp:
    writer=csv.writer(fp);writer.writerow(['blink','region_a','region_b','affected','count'])
    for i in range(0,101,5):
        t=BVHTree.FromPolygons(seq[i].tolist(),f.tolist(),all_triangles=True)
        counts=Counter((*sorted([labels[x],labels[y]]),bool(np.any(w[f[[x,y]]]>0))) for x,y in t.overlap(t) if x<y and not set(f[x]).intersection(f[y]))
        for key,c in counts.items():writer.writerow([i,*key,c])
        if i in (0,100):print(counts)
