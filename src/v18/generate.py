"""Neutral edition uses the GNM template, official semantic coefficients and shared head topology only."""
import sys,hashlib
from pathlib import Path
import numpy as np
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
if len(sys.argv)!=5:raise SystemExit("generate.py gnm_head.npz gnm_openxr_head.npz head_sparse_68.txt output_dir")
model,xr,lm,p=map(Path,sys.argv[1:])
p.mkdir(parents=True,exist_ok=True);(p/'Characters').mkdir(exist_ok=True)
n=np.load(model);rx=np.load(xr)
V=n['template_vertex_positions'];B=n['expression_basis']
groups=dict(zip(n['vertex_group_names'],n['vertex_groups']>.5))
left=groups['pupils']&groups['left_eye'];right=groups['pupils']&groups['right_eye']
k=np.loadtxt(lm);idx=k[:,::2].astype(int);weights=k[:,1::2].copy();weights/=weights.sum(1)[:,None]
def landmarks(X):return (X[...,idx,:]*weights[...,None]).sum(-2)
def ctr(X):
 a=X[...,left,:].mean(-2);b=X[...,right,:].mean(-2)
 return (a+b)*.5,(a-b)[...,0]
def norm(X):
 c,w=ctr(X);return (X-c)/w
c,w=ctr(V);scale=90/w
v=norm(V)*90;j=(n['template_joint_positions']-c)*scale
Q=n['quads']
W=np.stack([v[:,1],v[:,2],v[:,0]**2,v[:,2]**2])[:,Q].mean(2)
level=W[0]-.175*W[1]-.0027*W[2]-.0014*W[3]
Q=Q[np.sort(np.argpartition(level,-15389)[-15389:])]
sel=np.unique(Q)
assert len(sel)==15551
q=np.searchsorted(sel,Q)
assert q.shape==(15389,4)
edges,counts=np.unique(np.sort(np.stack((Q,np.roll(Q,1,axis=1)),2).reshape(-1,2)),axis=0,return_counts=True)
rim=np.unique(edges[counts==1]);rim=rim[v[rim,1]<-150]
v[rim,1]=np.minimum(-181,v[rim,1])
x,y,z=v.T
def bump(a,b,d,u,t,r):
 return np.exp(-(((abs(x)-a)/u)**2+((y-b)/t)**2+((z-d)/r)**2))*groups['skin']
eye=bump(46,-2,-3,31,19,24)
outer=bump(69,-3,-11,13,13,19)
corner=bump(32,-101,21,15,14,18)
lip=bump(0,-98,29,32,14,15)
jaw=bump(79,-104,-62,39,54,83)
delta=[]
def add(axis,b):
 a=np.zeros_like(v);a[:,axis]=b;delta.append(a)
add(0,(abs(x)-46)*np.sign(x)*eye*.26)
add(1,(y+2)*eye*.42)
add(1,outer*5)
add(0,outer*np.sign(x)*5)
add(2,groups['eyes']*4+eye*2.5)
add(2,eye*np.exp(-((abs(y+2)-10)/4)**2)*2.3)
add(1,(y+99)*lip*.42)
add(1,corner*6)
add(0,corner*np.sign(x)*5)
add(0,jaw*np.sign(x)*8)
add(1,-bump(0,-151,12,62,34,49)*9)
add(2,bump(0,-148,12,59,35,46)*7)

x,y,z=v.T;skin=groups['skin'];pair=np.sign(x)
shapes=[]
def bump(a,b,c,s,t,r):
 return np.exp(-(((abs(x)-a)/s)**2+((y-b)/t)**2+((z-c)/r)**2))*skin
def add(axis,q):
 a=np.zeros_like(v);a[:,axis]=q;shapes.append(a)
nose=bump(0,-48,33,27,24,29)
add(0,7*nose*x/14);add(1,8*nose);add(2,9*nose)
add(2,8*bump(0,-9,24,15,26,23));add(1,9*bump(48,33,15,43,19,32))
add(0,10*pair*bump(53,31,12,34,18,40))
eye=np.where(groups['eyes'],1.,bump(46,-1,-6,34,26,39))
add(0,7*pair*eye);add(1,7*eye)
cheek=bump(73,-57,0,40,46,60)
add(0,10*pair*cheek);add(2,12*cheek);add(1,10*cheek)
ear=np.maximum(bump(133,-36,-125,25,49,48),groups['ears']*.94)
add(0,10*pair*ear);add(1,12*ear);add(2,12*ear)
lips=bump(0,-99,23,47,22,34)
add(1,8*lips);add(2,9*lips);add(1,5*bump(11,-87,34,10,8,11))
add(0,8*x/28*bump(22,-144,7,31,20,40))
add(0,10*pair*bump(104,58,-92,45,65,118))
add(1,14*bump(0,179,-103,115,68,129))
add(2,12*bump(0,90,15,91,76,82))
add(2,-18*bump(0,42,-255,99,98,82))
add(1,10*bump(80,-104,-65,39,39,80))
add(0,7*pair*bump(17,-8,12,12,13,28))
assert len(shapes)==24
extra=np.stack(shapes)

E=np.concatenate([np.zeros_like(rx['expression_basis'][:1]),rx['expression_basis']])
mix=[[13,14],[33,34,5,6],[25,33,34],[23,24,25,60,61],[1,2,31,32],[17,18],[29,30],[19,20],[21,22],[15,16],[13,14],[39,40,51],[25],[43,44],[25,35,36,37,38],[41,42],[45,47],[23,24],[23,1],[1,2,29,30],[31,32,5,6],[25,25,13,14],[33,34,23,24]]
em=np.stack([E[q].sum(0)*(.52 if len(q)>2 else .78) for q in mix])
em[6]*=.03
basis_indices=np.r_[0:10,90:100,190:219]
es=np.vstack((em,E[1:69],B[basis_indices]))
for e in es:delta.append(e*scale)
delta.extend(extra)
delta.append(v*[.065,0,0])
D=np.stack(delta)[:,sel];D[:,np.isin(sel,rim),1]=0
marks=[np.linalg.norm(v[sel]-landmarks(v)[i],axis=1).argmin() for i in [36,39,42,45,37,44,48,54,51,57,8]]
def mark(aim,mask=groups['skin_exterior']):
 d=np.linalg.norm(v[sel]-aim,axis=1);d[~mask[sel]]=1e6;marks.append(d.argmin())
for i in [30,31,35,27,19,24]:mark(landmarks(v)[i])
for aim in [(-87,-55,0),(87,-55,0),(-136,-34,-132),(136,-34,-132),(-112,59,-75),(112,59,-75),(0,179,-100),(0,88,22),(0,50,-270),(-78,-109,-61),(78,-109,-61),(-14,-86,34),(14,-86,34)]:mark(aim)

assert len(marks)==30 and len(D)==177
with (p/'YA14.bin').open('wb') as f:
 def ints(a):np.asarray(a,'<i4').tofile(f)
 def floats(a):np.asarray(a,'<f4').tofile(f)
 ints([len(sel),len(q),len(D),len(marks)]);ints(q);ints(marks);ints((groups['left_eye']*1+groups['right_eye']*2)[sel]);floats(j);floats(v[sel]);floats(D)
(p/'keys.txt').write_text('\n'.join(n['expression_names'][basis_indices]))
(p/'channels.txt').write_text('\n'.join(rx['expression_names']))

print(sha(p/'YA14.bin'),len(rim),v[sel].min(0),v[sel].max(0))
