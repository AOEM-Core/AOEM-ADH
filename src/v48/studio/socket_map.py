"""Derive a periodic rim and a harmonic posterior chart from the matching socket mesh."""
import sys,hashlib
from pathlib import Path
import numpy as np

def bind(root,mapping,source):
    raw=(root/'YA14.bin').read_bytes()
    n,m,k,l=np.frombuffer(raw,'<i4',4)
    q=np.frombuffer(raw,'<i4',4*m,16).reshape(-1,4)
    model=np.load(source)
    sel=np.load(mapping)
    assert set(map(tuple,sel[q]))<=set(map(tuple,model['quads']))
    g=dict(zip(model['vertex_group_names'],model['vertex_groups'][:,sel]>.5))
    mask=np.fromfile(root/'regions.bin','u1',offset=32)
    use=q[g['eye_sockets'][q].all(1)&~((mask[q]&1)>0).all(1)]
    bd={a:b for face in use for a,b in zip(face,np.roll(face,-1)) if mask[a]&mask[b]&1}
    edges={i:set() for i in np.unique(use)}
    for face in use:
        for i,j in zip(face,np.roll(face,-1)):
            edges[i].add(j);edges[j].add(i)
    base=np.frombuffer(raw,'<f4',3*n,16+16*m+4*l+4*n+48).reshape(n,3)
    data=[]
    for side in [1,-1]:
        start=max(bd,key=lambda i:base[i,0]*side)
        row=[start]
        while bd[row[-1]]!=start:
            assert len(row)<40
            row.append(bd[row[-1]])
        assert len(row)==40
        seen=set(row);rows=[row]
        for _ in range(4):
            nxt=[]
            for i in rows[-1]:
                opts=edges[i]-seen
                assert len(opts)==1
                nxt.append(next(iter(opts)))
            rows.append(nxt);seen.update(nxt)
        cap=sorted(i for i in edges if i not in seen and base[i,0]*side>0)
        assert len(cap)==64
        angle=np.arange(40)*np.pi/20+(0 if side==1 else np.pi)
        circle=np.c_[np.cos(angle),np.sin(angle)]
        A=np.zeros((len(cap),len(cap)));B=np.zeros((len(cap),2))
        for k,i in enumerate(cap):
            A[k,k]=len(edges[i])
            for j in edges[i]:
                if j in cap:A[k,cap.index(j)]-=1
                else:B[k]+=circle[rows[-1].index(j)]
        uv=np.linalg.solve(A,B)
        # Walk three exterior rings starting at the posterior margin.
        rim=[row]; visited=set(rows[1])
        for depth in range(3):
            nxt=[]
            for i,a in enumerate(rim[-1]):
                b=rim[-1][(i+1)%40]
                opts=[face for face in q[(q==a).any(1)&(q==b).any(1)] if not set(face)&visited]
                if not opts:
                    nxt.append(-1)
                    continue
                face=opts[0];j=list(face).index(a)
                nxt.append(face[(j+1)%4] if face[(j-1)%4]==b else face[(j-1)%4])
            visited.update(rim[-1]);rim.append(nxt)
        assert min(min(x) for x in rim[:3])>=0
        data.append((np.array(rows),np.array(cap),circle,uv,np.array(rim[1:])))
    return data

if __name__=='__main__':
    import json
    root,mapping,source=map(Path,sys.argv[1:])
    chart=bind(root,mapping,source)
    path=root/'socket.json'
    if path.exists():raise FileExistsError(path)
    path.write_text(json.dumps(dict(base=hashlib.sha256((root/'YA14.bin').read_bytes()).hexdigest(),
        chart=[[a.tolist() for a in entry] for entry in chart])))
