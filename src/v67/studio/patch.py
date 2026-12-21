"""Static surface study. Inputs and calibrated camera tables are local."""
from pathlib import Path
import sys,numpy as np,csv,json
from PIL import Image,ImageDraw,ImageFont
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import camera,load,inputs,visible,matrix
app,sel,model,old,font,_,_,refs,dest=map(Path,sys.argv[1:10])
base=model.parent.parent
v46,face,eye,g,group,ids=load(app,base,sel)
mm=json.loads((old/'scale.json').read_text())['model_mm_per_u']
study=np.load(dest.parent/'v66/profile.npz')
v=study['fit']
q=study['q']
f=study['f']

skin=(np.fromfile(app/'regions.bin','u1',offset=32)[f]&1).all(1)
socket=g['eye_sockets'][f].any(1)&~g['eyes'][f].any(1)&~skin
ch=json.loads((app/'socket.json').read_text())['chart']
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v48/studio'))
from support import strips
rings=list(strips(app))

def cut(mesh,x,face=face):
    U=mesh[face]
    V=np.roll(U,1,axis=1)
    mask=(U[:,:,0]>x)!=(V[:,:,0]>x)
    u,b=U[mask],V[mask]
    return (u+(b-u)*((x-u[:,0])/(b[:,0]-u[:,0]))[:,None]).reshape(-1,2,3)
def depth(seg,y):
    l,h=seg.transpose(1,0,2)
    ok=(l[:,1]>y)!=(h[:,1]>y)
    l,h=l[ok],h[ok]
    if not ok.any():return np.nan
    return np.max(l[:,2]+(h[:,2]-l[:,2])*(y-l[:,1])/(h[:,1]-l[:,1]))

from collections import defaultdict
adj=defaultdict(list)
def edge(a,b):return tuple(sorted((int(a),int(b))))
for i,row in enumerate(q):
    for a,b in zip(row,np.roll(row,-1)):adj[edge(a,b)].append(i)

data=np.load(dest/'profile.npz')
p=data['fit'].copy()
verts=list(p)
removed=set()
new=[]
side_rows=[]
lookup={frozenset(row):i for i,row in enumerate(q)}
def add(pt):
    verts.append(pt)
    return len(verts)-1
def normal(x):
    return np.cross(x[1]-x[0],x[-1]-x[0])
for s,r,_ in rings:
    # Keep the lash edge fixed. Redistribute columns along the upper dome.
    for k in range(4,9):
        for j in range(3,14):
            i=r[k,j]
            if i<0 or min(r[k,j-1:j+2])<0:continue
            w=min(1.,(j-2)/2,(14-j)/2)
            sm=(p[r[k,j-1]]+p[r[k,j+1]])*.5
            verts[i]=p[i]+.52*w*(sm-p[i])
            verts[i][0]+=s*(8-j)*.16*w*min(1.,(k-3)/3)
            if k==4:verts[i]+=.41*w*(p[r[3,j]]-p[i])
            if k==5:verts[i]+=.11*w*(p[r[4,j]]-p[i])
    # Fit graded arcs across available regular columns. Preserve depth.
    for k in range(4,9):
        valid=np.flatnonzero(r[k,1:16]>=0)+1
        valid=valid[(valid>=2)&(valid<=14)]
        cols=r[k,valid]
        u=np.linspace(-1,1,len(cols))
        P=np.array([verts[i] for i in cols])
        for axis in (0,1,2):
            fit=np.polyval(np.polyfit(u,P[:,axis],2 if axis==1 else 3),u)
            for l,i in enumerate(cols):
                strength=[.33,.83,.3][axis]*(.45 if l in (0,len(cols)-1) else 1)
                verts[i][axis]+=strength*(fit[l]-verts[i][axis])
        for l,i in enumerate(cols):
            verts[i][1]+=[-.22,.10,1.05,1.65,1.8][k-4]*(1-u[l]**2)-[.42,.75,1.1,.75,.3][k-4]*u[l]**2
    a,b=r[4:6,2:15]
    A=[];B=[]
    for j,(i,l) in enumerate(zip(a,b)):
        t=verts[i];u=verts[l]
        if j in (0,len(a)-1):
            k=1 if j==0 else j-1
            t=.78*t+.22*verts[a[k]]
            u=.78*u+.22*verts[b[k]]
        A.append(add(.73*t+.27*u if j not in (0,len(a)-1) else .64*t+.36*u))
        B.append(add(.39*t+.61*u if j not in (0,len(a)-1) else .36*t+.64*u))
    for j in range(len(a)-1):
        old=lookup[frozenset([a[j],a[j+1],b[j+1],b[j]])]
        removed.add(old)
        def quad(row):
            if normal(np.array([verts[i] for i in row]))@normal(p[q[old]])<0:row=row[::-1]
            new.append(row)
        for l,h in [(a,A),(A,B),(B,b)]:
            quad([l[j],l[j+1],h[j+1],h[j]])
        if j==0:quad([a[0],A[0],B[0],b[0]])
        if j==len(a)-2:quad([a[-1],A[-1],B[-1],b[-1]])
    side_rows.append(np.stack([r[2,2:15],r[3,2:15],a,A,B,b]))
def edges(faces):
    from collections import Counter
    return Counter(edge(i,j) for i,j in zip(faces.ravel(),np.roll(faces,1,1).ravel()))
Q=np.vstack([np.delete(q,sorted(removed),0),new])
e0,e1=edges(q),edges(Q)
assert {k:n for k,n in e0.items() if n!=2}=={k:n for k,n in e1.items() if n!=2}
assert len(verts)-len(e1)+len(Q)==len(v)-len(e0)+len(q)
P=np.array(verts)
assert np.array_equal(P[:len(v)][g['eyes']],v[g['eyes']])
np.savez(dest/'patch.npz',fit=P,q=Q,base=v,baseq=q,rows=side_rows,mm=mm)
print(len(q),len(Q),len(P),len(new))
