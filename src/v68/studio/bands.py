from pathlib import Path
import sys,numpy as np
from collections import defaultdict
dest=Path(sys.argv[-1])
a=np.load(dest/'patch.npz')
p,Q=a['fit'],a['q']
def edge(i,j):return tuple(sorted((i,j)))
nbr=defaultdict(set)
for row in Q:
    e=[edge(i,j) for i,j in zip(row,np.roll(row,1))]
    for j in range(4):nbr[e[j]].add(e[(j+2)%4])
seen=set()
bands=[]
for e in nbr:
    if e in seen:continue
    found=set()
    todo=[e]
    while todo:
        i=todo.pop()
        if i in found:continue
        found.add(i);todo.extend(nbr[i])
    seen|=found
    bands.append(np.array(sorted(found)))

for i,ed in enumerate(bands):
    b=p[ed].mean(1)
    if np.any((b[:,1]>85)&(abs(b[:,0])<85)&(b[:,2]>-50)):
        print(i,len(ed),b.min(0).round(),b.max(0).round())
