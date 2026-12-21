"""Best front landmark least squares residual under shape-channel bounds."""
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import lsq_linear

raw = (Path(sys.argv[1])/'YA14.bin').read_bytes()
n,m,k,l = map(int,np.frombuffer(raw,'<i4',4))
marks = np.frombuffer(raw,'<i4',l,16+16*m)
delta = np.frombuffer(raw,'<f4',offset=16+4*(4*m+l+n+12)).reshape(-1,n,3)[1:]
# Front, no head or eye rotation. Remove the hidden occiput.
points = np.delete(marks,25)
a = np.fromfile('poses.bin','<f4').reshape(24,184)[0]
J = 2*delta[np.r_[0:12,152:177]][:,points,:2].reshape(37,-1).T.astype(float)
lo,hi = -np.ones(37),np.ones(37)
if a[183]:
    lo[-1],hi[-1] = -1,0
for i in [0,6,11,19,24]:
    for axis in range(2):
        target = np.zeros(len(points)*2)
        target[2*i+axis] = 8
        fit = lsq_linear(J,target,bounds=(lo,hi),method='bvls')
        if not fit.success:
            raise RuntimeError(fit.message)
        move = (J@fit.x).reshape(-1,2)
        print(i,'XY'[axis], 'target',move[i].round(3),'opposite',move[{0:3,6:7,19:20}.get(i,i)].round(3),
              'min L2', round(float(np.linalg.norm(fit.fun)),3))
