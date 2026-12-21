"""Temporal normal, triangle area and step checks scoped to the modified patch."""
from support import *
import csv
src,root=map(Path,sys.argv[1:])
raw=(root/'YA14.bin').read_bytes()
n,m=np.frombuffer(raw,'<i4',2)
f=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)[:,[0,1,2,0,2,3]].reshape(-1,3)
def seq(d):return np.fromfile(d/'dense.raw','f').reshape(3,101,n,3)
a,b=seq(src),seq(root)
changed=(a!=b).any((0,1,3))
f=f[changed[f].any(1)]
print('changed vertices',changed.sum(),'adjacent triangles',len(f))
with (root.parent/'temporal.csv').open('w',newline='') as file:
    tab=csv.writer(file)
    tab.writerow('build series percent max_step min_area_ratio max_area_ratio adjacent_normal_turns_ge90'.split())
    for name,frames in [('v46',a),('v48',b)]:
        for i,v in enumerate(frames):
            p,q,r=v[:,f].transpose(2,0,1,3)
            normal=np.cross(q-p,r-p)
            area=np.linalg.norm(normal,axis=2)
            rel=area/area[:1]
            turns=((normal[1:]*normal[:-1]).sum(2)<=0).sum(1)
            step=np.linalg.norm(np.diff(v[:,changed],axis=0),axis=2).max(1)
            print(name,i,step.max(),rel.min(),rel.max(),turns.sum())
            for j in range(100):
                tab.writerow([name,i,j+1,step[j],rel[j+1].min(),rel[j+1].max(),turns[j]])
