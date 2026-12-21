"""Adjust the two lower lid grids on their own evaluated surfaces."""
from pathlib import Path
import json
import sys
from collections import defaultdict

import numpy as np
from PIL import Image
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.sparse import coo_matrix, diags, eye, hstack, vstack
from scipy.sparse.linalg import spsolve

X = np.array([.15,.32,.50,.68,.85])
Y = np.array([.125,.255,.405,.55])


def sample(photo, config):
    cal = json.loads(Path(config).read_text(encoding='utf-8-sig'))
    a = np.asarray(Image.open(photo).convert('L'), dtype=float)
    if tuple(cal['shape']) != a.shape:
        raise ValueError('Image shape and calibration disagree')
    lx,lw = cal['left']
    rx,rw = cal['right']
    zero,unit = cal['vertical']
    i,j = np.indices(a.shape)
    right = j > cal['split']
    x = np.where(right,(j-rx)/rw,(lx-j)/lw)
    v = (i-zero)/unit
    gy,gx = np.gradient(gaussian_filter(a,1.))
    gx *= np.where(right,1.,-1.)
    # World +Y goes up, so projected dy/dx equals gx/gy on an image isoline.
    slopes = []
    for axis,(num,den) in enumerate(((gx,gy),(gy,gx))):
        slope = np.divide(num,den,out=np.zeros_like(den),where=den!=0)
        keep = (np.hypot(gx,gy)>4) & (abs(den)>0) & (abs(slope)<.75) & (v>.075) & (v<.71)
        table = np.empty((len(Y),len(X)))
        for row,y0 in enumerate(Y):
            for col,x0 in enumerate(X):
                samples = slope[keep & (abs(v-y0)<.11) & (abs(x-x0)<.125)]
                if len(samples)<20:
                    raise ValueError('Insufficient support in the wire reference')
                table[row,col] = np.median(samples)
        slopes.append(RegularGridInterpolator((Y,X),table))
    return slopes


def charts(data, seeds):
    spans = {}
    neighbours = defaultdict(set)
    for path in data['cage'].reshape(-1,4,2):
        i,j = path[0,0],path[-1,1]
        neighbours[i].add(j)
        neighbours[j].add(i)
        spans[i,j],spans[j,i] = path[:,0],path[::-1,1]
    def walk(i,j,length):
        seq = [i,j]
        for k in range(1,length):
            choices = [a for a in neighbours[j] if a!=i and
                       not (neighbours[i]&neighbours[a])-{j}]
            if len(choices)!=1:
                raise ValueError('Ambiguous direction at cage pole')
            i,j = j,choices[0]
            seq.append(j)
        return seq

    def expand(row):
        return np.r_[np.concatenate([spans[i,j] for i,j in zip(row,row[1:])]),row[-1]]

    # Cross-check propagation through every actual fine quad and all coarse rows.
    corner = {}
    for a,b,c,d in data['q'].tolist():
        for i,j,k,l in ((a,b,c,d),(b,c,d,a),(c,d,a,b),(d,a,b,c)):
            corner[i,j,l] = corner[i,l,j] = k
    result = []
    for start,down in seeds:
        spine = walk(start,down,11)
        rows = []
        for n,i in enumerate(spine):
            j = spine[n-1] if n else down
            sides = [a for a in neighbours[i] if a!=j and (neighbours[a]&neighbours[j])-{i}]
            inner,outer = sorted(sides,key=lambda k:abs(data['world_mm'][k,0]))
            rows.append(walk(i,inner,9)[:0:-1]+walk(i,outer,9))
        grid = np.empty((45,73),dtype=int)
        grid[0] = expand(rows[0])
        grid[:,0] = expand(np.asarray(rows)[:,0])
        for r in range(44):
            for c in range(72):
                grid[r+1,c+1] = corner[grid[r,c],grid[r+1,c],grid[r,c+1]]
        if (not np.array_equal(grid[::4],np.stack([expand(row) for row in rows])) or
            not np.array_equal(grid[:,::4].T,np.stack([expand(col) for col in zip(*rows)])) or
            len(np.unique(grid))!=grid.size):
            raise ValueError('Lower grid does not follow the cage')
        result.append(grid)
    return np.stack(result)


def local(points, upper_row):
    sign = np.sign(upper_row[36,0])
    width = sign*(upper_row[64,0]-upper_row[11,0])
    if width<=0:
        raise ValueError('Invalid canthus order')
    P = points.copy()
    P[...,0] = sign*(P[...,0]-upper_row[11,0])
    P[...,1] -= upper_row[36,1]
    return P,width


def s(t):
    t = np.clip(t,0,1)
    return t*t*(3-2*t)


def fair(skin,upper_row,field):
    # Express all moves in surface coordinates. Protect the rim, the
    # medial lacrimal area, the outer pole and both joins to the face.
    base,width = local(skin,upper_row)
    v,u = np.indices(skin.shape[:2],dtype=float)
    grid = np.arange(u.size).reshape(u.shape)
    free = (v>0)&(v<44)&(u>4)&(u<72)
    free &= ~(((u<=13)|(u>=65))&(v<=7))
    free &= ~((u>=69)&(v<13))
    selected = np.flatnonzero(free)
    D = eye(u.size,format='csr')[:,selected]
    def diff(axis,k):
        ids = np.lib.stride_tricks.sliding_window_view(grid,k+1,axis=axis).reshape(-1,k+1)
        c = [-1,1] if k==1 else [1,-2,1]
        return coo_matrix((np.tile(c,len(ids)),(np.repeat(np.arange(len(ids)),len(c)),
                            ids.ravel())),shape=(len(ids),u.size)).tocsr()
    f1,f2 = [diff(a,1) for a in (1,0)]
    h1,h2 = [diff(a,2) for a in (1,0)]
    J = np.gradient(base,axis=(0,1))
    xyz = base.reshape(-1,3).T
    dp = [hstack([diags(g[...,k].ravel())@D for g in J],format='csr') for k in range(3)]
    A,B = [],[]
    for family,mat in enumerate((f1,f2)):
        ax = 1-family
        p,q = np.moveaxis(base,ax,0)[:-1],np.moveaxis(base,ax,0)[1:]
        mid = np.moveaxis((p+q)*.5,0,ax).reshape(-1,3)
        x,y = mid[:,0]/width,-mid[:,1]/width
        direction = field[family]((y.clip(Y[0],Y[-1]),x.clip(X[0],X[-1])))
        w = s((x+.04)/.26)*s((1.13-x)/.28)*s((.70-y)/0.26)
        w *= s((y+.015)/.14) if not family else 0.51+0.49*s(y/.14)
        w *= (5.13 if not family else 5.8)/np.maximum(.25,np.hypot(mat@xyz[0],mat@xyz[1]))
        a,b = 1-family,family
        A.append(diags(w)@(mat@dp[a]-diags(direction)@mat@dp[b]))
        B.append(-w*(mat@xyz[a]-direction*(mat@xyz[b])))
    # Penalize sudden changes in the projected and depth tangents as
    # well as bunching in parameter space. The two boundaries are fixed.
    for k,scale in enumerate((1.,1.,.55)):
        for h,lam in ((h1,12.0),(h2,21.0)):
            w = scale*lam
            A.append(w*h@dp[k])
            B.append(-w*(h@xyz[k]))
    for mat in (f1,f2):
        size = np.linalg.norm(mat@xyz.T,axis=1)
        # Discourage sharp turns on short segments.
        div = diags(1./np.maximum(size,.13))@mat
        axis = 1 if mat is f1 else 0
        dims = (45,72) if axis else (44,73)
        ids = np.arange(len(size)).reshape(dims)
        ids = np.moveaxis(ids,axis,-1)
        h = div[ids[:,1:].ravel()] - div[ids[:,:-1].ravel()]
        for k in range(3):
            A.append(5.0*h@dp[k])
            B.append(-5.0*(h@xyz[k]))
    border = D[np.flatnonzero(((u==5)|(u==71)|(v==43)).ravel())]
    from scipy.sparse import block_diag
    reg = vstack([.04*D,.35*f1@D,.42*f2@D,4.7*h1@D,5.7*h2@D,2.4*border])
    A.append(block_diag([reg,reg]))
    B.append(np.zeros(2*reg.shape[0]))
    A = vstack(A,format='csr')
    sol = spsolve((A.T@A).tocsc(),A.T@np.concatenate(B))
    dv,du = [(D@a).reshape(v.shape) for a in np.split(sol,2)]
    for rate in .91**np.arange(24):
        a,b = v+rate*dv,u+rate*du
        av,au = np.gradient(a)
        bv,bu = np.gradient(b)
        jac = av*bu-au*bv
        if jac.min()>.47 and av.min()>.5 and bu.min()>.5 and max(abs(dv).max(),abs(du).max())*rate<6.:
            break
    else:
        raise ValueError('No admissible step')
    moved = free & (np.hypot(a-v,b-u)>1e-6)
    result = skin.copy()
    result[moved] = np.stack([map_coordinates(comp,[a[moved],b[moved]],order=3,mode='nearest')
                              for comp in np.moveaxis(skin,-1,0)],axis=-1)
    print('rate, min jacobian, peak travel',rate,jac.min(),np.linalg.norm(result-skin,axis=-1).max())
    return result


def build(source,dest,photo,config,sealed,seeds,field=None):
    with np.load(source,allow_pickle=False) as f:
        data = dict(f)
    with np.load(sealed,allow_pickle=False) as f:
        contact = np.stack([f['ix'][f[k]] for k in ('hi','lo')])
    points = data['world_mm']
    if np.intersect1d(*contact).size or np.max(np.linalg.norm(np.diff(points[contact],axis=0),axis=2))>1.e-4:
        raise ValueError('Expected a sealed, unwelded reference')
    if field is None:
        field = sample(photo,config)
    lower = charts(data,seeds)
    out = points.copy()
    for grid,top in zip(lower,data['charts']):
        out[grid] = fair(points[grid],points[top[0]],field)
    changed = np.any(out!=points,axis=1)
    for keep in (contact,lower[:,0],data['charts'],data['extra']):
        if changed[keep].any():
            raise ValueError('Attempted to move a protected vertex')
    data['fit'][changed] += (out[changed]-points[changed])/float(data['mm'])
    data.update(lower=lower,contact=contact,world_mm=out)
    print('moved lower vertices',changed.sum())
    with Path(dest).open('xb') as f:
        np.savez(f,**data)


if __name__=='__main__':
    build(*sys.argv[1:6],np.array(sys.argv[6:],dtype=int).reshape(2,2))
