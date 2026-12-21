"""Redistribute local quad strips tangentially while preserving eyelid registration."""
import argparse
from collections import defaultdict
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, diags, vstack
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from ring import ramp
from unfold import scan


def strips(q):
    # At an ordinary quad vertex, follow the edge that shares no face
    # with the incoming edge. Do not propagate across a pole.
    adj = defaultdict(set)
    other = defaultdict(set)
    for i,j,k,l in q.tolist():
        for a,b,c in ((i,j,k),(j,k,l),(k,l,i),(l,i,j)):
            adj[b].update([a,c])
            other[b,a].add(c)
            other[b,c].add(a)
    turn = {}
    for (b,a),nb in other.items():
        if len(adj[b])!=4 or len(nb)!=2:
            continue
        o = adj[b]-nb-{a}
        if len(o)==1:
            turn[a,b] = next(iter(o))
    return np.array([(turn[b,a],a,b,c) for (a,b),c in turn.items()
                     if a<b and (b,a) in turn])


def matrix(t, a, size):
    rows = np.arange(len(t)).repeat(len(a))
    return coo_matrix((np.tile(a,len(t)),(rows,t.ravel())),shape=(len(t),size)).tocsr()


def dot(a,b):
    return (a*b).sum(-1)


def project(p, tri, ids, delta):
    # Intersect a normal line at the proposed point with nearby triangles
    # of the unedited mesh. Never switch to another sheet through a crease.
    faces = p[tri]
    u,v,w = faces.transpose(1,0,2)
    normal = np.cross(v-u,w-u)
    at = np.zeros_like(p)
    for idx in tri.T:
        np.add.at(at,idx,normal)
    at /= np.maximum(np.linalg.norm(at,axis=1,keepdims=True),1.e-12)
    tree = cKDTree(faces.mean(1))
    out = p.copy()
    for start in range(0,len(ids),360):
        group = ids[start:start+360]
        direction = at[group,None]
        pos = p[group]+delta[start:start+360]
        ix = tree.query(pos,k=48)[1]
        a,b,c = faces[ix].transpose(2,0,1,3)
        l,m = b-a,c-a
        d = pos[:,None]-a
        n = normal[ix]
        denom = dot(n,direction)
        posface = denom>.7*np.linalg.norm(n,axis=2)
        denom[~posface] = 1.
        f = dot(np.cross(d,m),direction)/denom
        g = dot(np.cross(l,d),direction)/denom
        h = -dot(d,n)/denom
        ok = posface & (f>=-1.e-7)&(g>=-1.e-7)&(f+g<=1.0000001)
        length = np.where(ok,abs(h),np.inf)
        i,j = np.arange(len(pos)),length.argmin(1)
        valid = length[i,j]<.12
        out[group[valid]] = (pos+direction[:,0]*h[i,j,None])[valid]
    return out


def smooth(data,scale):
    p,q = data['world_mm'],data['q']
    x,y,z = p.T
    # Operate on the temporal turn, forehead fan, lower orbital apron,
    # and bridge. Keep the inner wall, support strips and aperture fixed.
    weight = ramp((z-38)/15)*ramp((64-abs(x))/9)
    weight *= ramp((y+34)/12)*ramp((26-y)/12)
    weight *= ramp((abs(x)-18)/13)+.42*ramp((14-abs(x))/6)*ramp((y+16)/9)
    weight *= ramp((np.hypot(abs(x)-41,y+4)-2.)/5.)
    fixed = np.unique(np.r_[data['charts'][:,:9].ravel(),data['lower'][:,:4].ravel(),
                             data['extra'].ravel(),data['contact'].ravel()])
    weight[fixed] = 0
    region = q[(weight[q]>0).any(1)]
    faces = region[:,[0,1,2,0,2,3]].reshape(-1,3)
    a,b,c = p[faces].transpose(1,0,2)
    n = np.cross(b-a,c-a)
    visible = n[:,2]+np.sign(a[:,0])*n[:,0]>.40*np.linalg.norm(n,axis=1)
    weight[faces[~visible]] = 0
    free = np.flatnonzero(weight>.012)
    near = np.unique(region)
    t = strips(q[np.isin(q,near).any(1)])
    t = t[(weight[t]>.012).any(1)]
    count = len(p)
    grad = matrix(t[:,1:3],[-1.,1.],count)
    bend = matrix(t[:,:3],[1.,-2.,1.],count)
    jerk = matrix(t,[-1.,3.,-3.,1.],count)
    loss = vstack([scale**3*jerk, .46*scale**2*bend]).tocsr()
    A = loss[:,free]
    G = grad[:,free]
    disp = spsolve((A.T@A+1.6*(G.T@G)+diags(weight[free]**-2)).tocsc(),-A.T@(loss@p))
    norm = np.zeros_like(p)
    for v in faces.T:
        np.add.at(norm,v,n)
    axis = norm[free]
    disp -= axis*(dot(disp,axis)/dot(axis,axis))[:,None]
    disp *= (1.+(np.linalg.norm(disp,axis=1)/1.4)**4)[:,None]**(-.25)
    tri = region[:,[0,1,2,0,2,3,1,2,3,1,3,0]].reshape(-1,3)
    def cross(a):
        i,j,k = a[tri].transpose(1,0,2)
        return np.cross(j-i,k-i)
    old = cross(p)
    for gain in .78**np.arange(12):
        result = project(p,faces,free,gain*disp)
        new = cross(result)
        quality = dot(new,old)/dot(old,old)
        if quality.min()>.53 and quality.max()<1.72:
            break
    else:
        raise ValueError('Unsafe redistribution')
    report = scan(result,q)
    if report['folded'] or report['alternate_only'] or not np.array_equal(result[fixed],p[fixed]):
        raise ValueError('Fold or locked vertex motion')
    def measure(a):
        x = a[t[:,1]]-a[t[:,0]]
        y = a[t[:,2]]-a[t[:,1]]
        angle = np.degrees(np.arccos(np.clip(dot(x,y)/np.sqrt(dot(x,x)*dot(y,y)),-1.,1.)))
        return np.percentile(angle,[50,95,99]).tolist()
    print(json.dumps(dict(before=measure(p),after=measure(result),gain=gain,
                          moved=int((result!=p).any(1).sum()),peak=np.linalg.norm(result-p,axis=1).max(),
                          scan=report),allow_nan=False))
    data['fit'] += (result-p)/data['mm']
    data['world_mm'] = result


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('src',type=Path)
    parser.add_argument('dst',type=Path)
    parser.add_argument('--scale',type=float,default=3.4)
    args = parser.parse_args()
    if not 1<=args.scale<=6:
        parser.error('Unsupported scale')
    with np.load(args.src,allow_pickle=False) as f:
        data = dict(f)
    smooth(data,args.scale)
    with args.dst.open('xb') as f:
        np.savez(f,**data)
