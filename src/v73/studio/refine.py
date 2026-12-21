"""Fair edge directions in surface coordinates, starting with a v72 closed pose."""
from pathlib import Path
import argparse
import os
import sys
import numpy as np
from scipy.interpolate import RectBivariateSpline, RegularGridInterpolator
from scipy.sparse import eye, hstack, vstack, diags, coo_matrix, block_diag
from scipy.sparse.linalg import spsolve

src = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(src/'v72/studio'),str(src/'v71/studio')]
import lower
import directions


def samples(image,calibration):
    previous = os.environ.get('ADH_FLOW_CONFIG')
    try:
        os.environ['ADH_FLOW_CONFIG'] = str(calibration)
        upper = directions.sample(image)
        low = [x.values for x in lower.sample(image,calibration)]
    finally:
        if previous is None:
            os.environ.pop('ADH_FLOW_CONFIG',None)
        else:
            os.environ['ADH_FLOW_CONFIG'] = previous
    return np.array([upper,low])


def fit_patch(grid,reference,below,fields,iterations,fairness,alignment,profile=False,medial=0.):
    # Evaluate every step on the original patch. Accumulating 3D displacements
    # would gradually take the fitted rows off the source surface.
    base,width = lower.local(grid,reference)
    ny,nx = grid.shape[:2]
    v,u = np.indices((ny,nx),dtype=float)
    surf = [RectBivariateSpline(np.arange(ny),np.arange(nx),g) for g in np.moveaxis(base,2,0)]
    ids = np.arange(ny*nx).reshape(ny,nx)
    def diff(axis):
        nodes = np.lib.stride_tricks.sliding_window_view(ids,2,axis=axis).reshape(-1,2)
        return coo_matrix((np.tile([-1.,1.],len(nodes)),(np.repeat(np.arange(len(nodes)),2),
                  nodes.ravel())),shape=(len(nodes),ids.size)).tocsr()
    def adjacent(x,axis):
        # Difference rank of consecutive segments within one chain.
        ix = np.arange(x.shape[0]).reshape((ny-(axis==0),nx-(axis==1)))
        p,q = np.moveaxis(np.lib.stride_tricks.sliding_window_view(ix,2,axis=axis),-1,0)
        return x[q.ravel()]-x[p.ravel()]
    # A narrow stationary band preserves tangency to neighbouring face patches.
    free = (v>0)&(v<ny-1)&(u>1)&(u<nx-2)
    free &= ~(((u<12)|(u>61))&(v<5))
    free &= ~(((u<5)|(u>68))&(v<8))
    if profile and not below:
        free &= v>8
    I = eye(ids.size,format='csr')[:,np.flatnonzero(free)]
    D = [diff(1),diff(0)]
    reg = vstack([.22*I, .72*D[0]@I,.72*D[1]@I,4*adjacent(D[0],1)@I,
                  4*adjacent(D[1],0)@I,2.25*I[np.flatnonzero((v==ny-2)|(u==2)|(u==nx-3))]])
    penalty = block_diag([reg,reg],format='csr')
    ys = lower.Y if below else np.array([.16,.30,.46,.60])
    xs = lower.X
    def interpolate(i,j):
        return RegularGridInterpolator((ys,xs),np.arctan(fields[i,int(below),j]))
    estimates = [[interpolate(i,j) for i in range(2)] for j in range(2)]
    state = np.zeros(2*I.shape[1])
    def coords(values):
        a,b = [I@w for w in np.split(values,2)]
        return v.ravel()+a,u.ravel()+b
    def evaluate(a,b,dx=0,dy=0):
        return np.array([s.ev(a,b,dx,dy) for s in surf])
    for step in range(iterations):
        r,c = coords(state)
        P = evaluate(r,c)
        dr,dc = evaluate(r,c,1,0),evaluate(r,c,0,1)
        jac = [hstack([diags(w)@I,diags(z)@I]).tocsr() for w,z in zip(dr,dc)]
        A,B = [penalty],[-penalty@state]
        for j,F in enumerate(D):
            # Angles are unoriented. Only use samples away from the canthus
            # folds where the tangent is supported by both registered images.
            axis = 1-j
            Q = P.T.reshape(ny,nx,3)
            mid = np.lib.stride_tricks.sliding_window_view(Q,2,axis=axis).mean(-1).reshape(-1,3)
            x,y = mid[:,0]/width,(-1 if below else 1)*mid[:,1]/width
            query = (np.clip(y,*ys[[0,-1]]),np.clip(x,*xs[[0,-1]]))
            a,b = [f(query) for f in estimates[j]]
            # Reduce the influence of strongly disputed orientations.
            mix = (.59 if j else .38) if below else (.40 if j else .21)
            if j and below:
                mix = mix+.35*lower.s((x-.35)/.34)
            if profile:
                mix=.23 if below else .19
            target = (1-mix)*a+mix*b
            T = F@P.T
            Ln = np.maximum(np.linalg.norm(T,axis=1),.06)
            angle = np.arctan2(T[:,1-j],T[:,j])
            # Where the image directions disagree, keep tangents already
            # between the two estimates close to their current orientation.
            home = D[j]@base.reshape(-1,3)
            orig = (np.arctan2(home[:,1-j],home[:,j])+np.pi/2)%np.pi-np.pi/2
            nearest = np.clip(orig,np.minimum(a,b),np.maximum(a,b))
            inertia = (.39 if j else .24)*lower.s(np.abs(a-b)/.14)
            target = target+(nearest-target)*inertia
            err = (angle-target+np.pi/2)%np.pi-np.pi/2
            trust = 1/np.sqrt(1+((a-b)/.30)**2)
            w = lower.s((x+.04)/.20)*lower.s((1.08-x)/.20)
            w *= lower.s((y+.03)/.14)*lower.s(((.69 if below else .82)-y)/.20)
            if below and j:
                # Stay near the detail field in the cheek transition, where
                # the more distant crop resolves only a few vertical edges.
                w *= 1+.76*lower.s((y-.35)/.16)
            w *= trust*alignment*(1.12 if j else .91)
            if j:
                w *= 1.6 if below else 1.3
                if profile and below:
                    w *= 1.+medial*np.exp(-((x-.21)/.145)**2)
            # Resolve sharp, conflicting samples by downweighting the data
            # term relative to continuity across the entire patch.
            w *= trust
            w *= np.minimum(1.7,np.sqrt(1+(err/.21)**2))
            ax,ay = (T[:,j],T[:,1-j])
            den = np.maximum(.12**2,ax**2+ay**2)
            A.append(diags(w*ax/den)@F@jac[1-j]-diags(w*ay/den)@F@jac[j])
            B.append(-err*w)
            # Normalize legs before measuring the 3D turn. Use the Jacobian
            # of a unit vector, projecting out the length change.
            U = T/Ln[:,None]
            draw = [diags(1/Ln)@F@J for J in jac]
            radial = sum(diags(d)@w for d,w in zip(U.T,draw))
            for k in range(3):
                der = draw[k]-diags(U[:,k])@radial
                A.append(fairness*adjacent(der,axis))
                B.append(-fairness*adjacent(U[:,k],axis))
            # Avoid abrupt length ratios within the same edge chain.
            A.append(.48*fairness*adjacent(radial,axis))
            B.append(-.48*fairness*adjacent(np.log(Ln),axis))
        mat = vstack(A,format='csr')
        stepper = spsolve((mat.T@mat).tocsc(),mat.T@np.concatenate(B))
        for amount in .78**np.arange(28):
            test = state+amount*stepper
            h,k = [x.reshape(v.shape) for x in coords(test)]
            hv,hu = np.gradient(h)
            kv,ku = np.gradient(k)
            det = hv*ku-hu*kv
            if (det.min()>.50 and hv.min()>.48 and ku.min()>.48 and
                    abs(test).max()<3.8 and np.min(np.diff(h,axis=0))>.38 and
                    np.min(np.diff(k,axis=1))>.38):
                state=test
                break
        else:
            break
    moved = np.hypot(*np.split(state,2)) > 1.e-6
    pts = ids[free][moved]
    adjusted = grid.copy().reshape(-1,3)
    final = evaluate(*coords(state)).T
    final[:,0] = np.sign(reference[36,0])*final[:,0]+reference[11,0]
    final[:,1] += reference[36,1]
    adjusted[pts] = final[pts]
    print('lower' if below else 'upper',len(pts),'peak parameter shift',abs(state).max(),
          'peak spatial shift',np.linalg.norm(adjusted-grid.reshape(-1,3),axis=1).max())
    return adjusted.reshape(grid.shape)


def solve(args):
    with np.load(args.source,allow_pickle=False) as f:
        data = dict(f)
    fields = np.stack([samples(args.primary,args.cal_primary),samples(args.detail,args.cal_detail)])
    p = data['world_mm']
    q = p.copy()
    for below,key in enumerate(('charts','lower')):
        for ids,top in zip(data[key],data['charts']):
            q[ids] = fit_patch(p[ids],p[top[0]],below,fields,args.iterations,
                               *(args.lower_weights if below and args.lower_weights else (args.fairness,args.alignment)),
                               args.profile,args.medial)
    moved = np.any(q!=p,1)
    for locked in (data['charts'][:,0],data['lower'][:,0],data['contact'],data['extra']):
        if moved[locked].any():
            raise ValueError('Rim, contact or globe moved')
    data['fit'][moved] += (q[moved]-p[moved])/data['mm']
    data['world_mm'] = q
    with args.dest.open('xb') as f:
        np.savez(f,**data)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for key in ('source','primary','cal_primary','detail','cal_detail','dest'):
        cli.add_argument(key,type=Path)
    cli.add_argument('--iterations',type=int,default=3)
    cli.add_argument('--fairness',type=float,default=7.)
    cli.add_argument('--alignment',type=float,default=3.4)
    cli.add_argument('--profile', action='store_true',help='Hold upper side guides while fitting a new front view')
    cli.add_argument('--medial',type=float,default=0.)
    cli.add_argument('--lower-weights',nargs=2,type=float,metavar=('FAIRNESS','ALIGNMENT'))
    solve(cli.parse_args())
