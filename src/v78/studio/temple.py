"""Apply half the vertical component of a v74 temple pass. Audit before use."""
import sys
from pathlib import Path
import numpy as np

def trial(base, temple, dest):
    with np.load(base, allow_pickle=False) as f, np.load(temple, allow_pickle=False) as t:
        d = dict(f)
        for key in ('q', 'cage', 'extra', 'frame', 'contact', 'charts', 'lower'):
            if not np.array_equal(d[key], t[key]):
                raise ValueError(key)
        delta = (t['world_mm'] - d['world_mm']) * [0., .5, 0.]
    locked = np.r_[d['extra'].ravel(), d['contact'].ravel(),
                   d['charts'][:, :9].ravel(), d['lower'][:, :3].ravel()]
    if delta[locked].any() or not np.isfinite(delta).all():
        raise ValueError('Invalid temple pass')
    d['world_mm'] += delta
    d['fit'] += delta / d['mm']
    with Path(dest).open('xb') as f:
        np.savez(f, **d)

if __name__ == '__main__':
    trial(*sys.argv[1:])
