"""Use two separately calibrated references without identifying lines by index."""
import argparse
import os
from pathlib import Path
import runpy
import sys

import numpy as np
from scipy.interpolate import RegularGridInterpolator
import lower

previous = Path(__file__).resolve().parents[2]/'v71'/'studio'
sys.path.insert(0,str(previous))
import directions


def mix(a,b,weights):
    # Both fields use the same signed slope convention, magnitude < 0.75.
    # Their angles are within a single half-turn so linear angle blending is safe.
    return np.tan((1-weights)*np.arctan(a)+weights*np.arctan(b))


def evaluate(args):
    old = os.environ.get('ADH_FLOW_CONFIG')
    photos = [args.primary,args.detail]
    configs = [args.cal_primary,args.cal_detail]
    a,b = [],[]
    try:
        for photo,config in zip(photos,configs):
            os.environ['ADH_FLOW_CONFIG'] = str(config)
            a.append(directions.sample(photo))
            b.append(np.stack([f.values for f in lower.sample(photo,config)]))
    finally:
        if old is None:
            os.environ.pop('ADH_FLOW_CONFIG',None)
        else:
            os.environ['ADH_FLOW_CONFIG'] = old
    weights = np.array(args.weights).reshape(2,2,1,1)
    if not np.isfinite(weights).all() or weights.min()<0 or weights.max()>1:
        raise ValueError('Use fractions in [0,1]')
    upper_field = mix(*a,weights[0])
    # The fine reference resolves the fan of columns near the outer canthus.
    blend = np.broadcast_to(weights[1],b[0].shape).copy()
    blend[1] += args.lateral*lower.s((lower.X-.44)/.39)
    if not np.isfinite(blend).all() or blend.min()<0 or blend.max()>1:
        raise ValueError("Invalid lateral mixing weight")
    lower_field = [RegularGridInterpolator((lower.Y,lower.X),m) for m in mix(*b,blend)]
    # Reuse the archived v71 entry point. Its only direction input is the
    # sample function and its only output is a new mesh archive.
    original,reader = sys.argv,directions.sample
    entry = previous/'lid_flow.py'
    try:
        sys.argv = list(map(str,(entry,args.source,args.upper,*args.seeds[:4],args.primary)))
        directions.sample = lambda photo: upper_field
        runpy.run_path(str(entry),run_name='__main__')
    finally:
        directions.sample = reader
        sys.argv = original
    lower.build(args.upper,args.trial,None,None,args.sealed,
                np.asarray(args.seeds[4:]).reshape(2,2),field=lower_field)


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ('source','upper','trial','sealed','primary','cal_primary','detail','cal_detail'):
        cli.add_argument(name,type=Path)
    cli.add_argument('seeds',type=int,nargs=8)
    cli.add_argument('--weights',type=float,nargs=4,default=[.25,.42,.28,.48])
    cli.add_argument('--lateral',type=float,default=.42)
    evaluate(cli.parse_args())
