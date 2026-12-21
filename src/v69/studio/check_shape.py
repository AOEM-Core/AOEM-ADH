"""Compare two variable-topology head meshes at frozen cameras (no refitting).

Usage: check_shape.py REFERENCE_VIEWS BASE.npz CANDIDATE.npz OUTPUT_DIR
Reference images and measurements stay local. 07 views are historical fit
inputs. 02 profiles are held out for this round only, and were seen before.
Additional virtual angles compare meshes only and cannot prove likeness.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import label

ROOT = Path(__file__).resolve().parents[3]


def load(path):
    with np.load(path, allow_pickle=False) as a:
        p, q = a["fit"].astype(float), a["q"]
    if (p.ndim != 2 or p.shape[1] != 3 or q.ndim != 2 or q.shape[1] != 4 or
            not np.isfinite(p).all() or q.dtype.kind not in "iu" or
            q.min() < 0 or q.max() >= len(p)):
        raise ValueError(f"Invalid mesh {path.name}")
    # Include the Studio 0-2 diagonal. A non-planar quad can fold in
    # projection, in which case an internal edge may be a silhouette.
    perimeter = np.stack((q.ravel(), np.roll(q, 1, 1).ravel()), axis=1)
    e = np.vstack((perimeter,q[:,[0,2]]))
    return p, np.unique(np.sort(e, axis=1), axis=0)


def project(mesh, cam):
    p, edges = mesh
    x, y, scale, yaw, pitch, roll = cam
    c, d, e = np.cos(np.deg2rad([yaw, pitch, roll]))
    s, t, u = np.sin(np.deg2rad([yaw, pitch, roll]))
    a = p[:, 0] * c + p[:, 2] * s
    b = p[:, 1] * d - (p[:, 2] * c - p[:, 0] * s) * t
    return np.column_stack((x + scale * (e*a-u*b), y - scale * (e*b+u*a)))[edges]


def scan(segments):
    """Return exact left and right intersections at integer pixel centers."""
    a, b = segments.transpose(1, 0, 2)
    starts = np.ceil(np.minimum(a[:, 1], b[:, 1])).astype(int).clip(0, 504)
    stops = np.ceil(np.maximum(a[:, 1], b[:, 1])).astype(int).clip(0, 504)
    counts = stops - starts
    ix = np.repeat(np.arange(len(a)), counts)
    y = starts[ix] + np.arange(len(ix)) - (counts.cumsum() - counts)[ix]
    t = (y-a[ix, 1]) / (b[ix, 1]-a[ix, 1])
    x = a[ix, 0] + t * (b[ix, 0]-a[ix, 0])
    lo = np.full(504, np.inf)
    hi = np.full(504, -np.inf)
    np.minimum.at(lo, y, x)
    np.maximum.at(hi, y, x)
    return np.stack((lo, hi), axis=1)


def image_mask(path, scalp):
    with Image.open(path) as im:
        rgb = np.array(im.convert('RGB'), dtype=float)
    if rgb.shape != (504, 504, 3):
        raise ValueError("Unexpected reference dimensions")
    r, _, b = rgb.transpose(2, 0, 1)
    mask = r-b > -1 if scalp else (r-b > 15) & (r > 145)
    lab, n = label(mask)
    if not n:
        raise ValueError("Foreground extraction failed")
    return lab == 1 + np.argmax(np.bincount(lab.ravel())[1:])


def target(mask, rows):
    m = mask[rows]
    if not m.any(axis=1).all():
        raise ValueError("Missing reference scanlines")
    return np.column_stack((m.argmax(axis=1)-.5, 503.5-m[:, ::-1].argmax(axis=1)))


def stats(d):
    return [np.mean(abs(d)), np.percentile(abs(d), 95), np.max(abs(d))]


def compare(ref, path_a, path_b, out):
    paths = [path_a, path_b]
    meshes = [load(p) for p in paths]
    cfg = ROOT / 'private/v24/joint.json'
    other = ROOT / 'private/v49/camera.csv'
    inputs = [*paths, cfg, other]
    views = json.loads(cfg.read_text())['views']
    with other.open(newline='') as file:
        independent = {v['view']: [float(v[k]) for k in 'x y scale yaw pitch roll'.split()]
                       for v in csv.DictReader(file) if v['mode'] == 'free'}
    summaries, details = [], []

    def record(key, kind, projections, rows, cols, goal=None):
        x, y = [z[rows][:, cols] for z in projections]
        if not np.isfinite([x, y]).all():
            raise ValueError(f'Missing silhouette at {key} {kind}')
        # Signed candidate minus baseline shift for mesh-only comparisons.
        shift = y-x
        if goal is None:
            before = after = ['', '', '']
            mae_delta = ''
            value = np.abs(shift)
        else:
            before, after = stats(x-goal), stats(y-goal)
            mae_delta = after[0] - before[0]
            value = np.abs(y-goal)
        i, j = np.unravel_index(value.argmax(), value.shape)
        summaries.append([kind, key, x.size, *before, *after, mae_delta,
                          *stats(shift), rows[i], cols[j]])
        for idx, row in enumerate(rows):
            for col, side in enumerate(cols):
                details.append([kind, key, row, side, '' if goal is None else goal[idx,col],
                                x[idx,col], y[idx,col]])

    for n in range(1, 7):
        key = f'07_{n:02d}'
        path, = ref.glob('*/' + key + '*.png')
        inputs.append(path)
        mask = image_mask(path, True)
        view = views[key]
        cx, cy, size, yaw = view['camera']
        cam = cx, cy, size/90., yaw, 0, 0
        rows = np.arange(74, 373 if n in (2,5) else 376)
        goal = target(mask, rows)
        # Abort if source files diverged from the locked 24B annotations.
        expected = np.column_stack((np.repeat(rows,2), np.tile([-1,1],len(rows)),goal.ravel()))
        np.testing.assert_array_equal(expected, view['curve'])
        p = [project(m,cam) for m in meshes]
        horizontal = [scan(z) for z in p]
        record(key,'scalp',horizontal,rows,[0,1],goal)
        sel = rows < 180
        record(key,'forehead_height',horizontal,rows[sel],[0,1],goal[sel])
        # Extra crown sample, including the apex above the historical rows.
        top = np.nonzero(mask.any(axis=1))[0][0]
        middle = int(np.round(np.mean(np.nonzero(mask[top])[0])))
        cols = np.arange(middle-65,middle+66)
        record(key,'crown', [scan(z[:,:,::-1]) for z in p],cols,[0],target(mask.T,cols)[:,:1])

    for n in (4, 6):
        key = f'02_{n:02d}'
        path, = ref.glob('*/' + key + '*.png')
        inputs.append(path)
        mask = image_mask(path, False)
        # Ignore hair, occiput and eyelids. Only the exposed profile between
        # lower nasal bridge and upper chin is used, at frozen v49 cameras.
        rows = np.arange(254, 361)
        side = 0 if n == 4 else 1
        record(key,'profile', [scan(project(m,independent[key])) for m in meshes],
               rows,[side],target(mask,rows)[:,[side]])

    for angle in (-150, -120, -60, -15, 15, 60, 120, 150):
        rad = np.deg2rad(angle)
        cam = 252+100*np.sin(rad), 246, 1, angle, 0, 0
        record(str(angle),'virtual', [scan(project(m,cam)) for m in meshes],
               np.arange(78,372),[0,1])

    for kind in ('scalp','forehead_height','crown','profile','virtual'):
        z = np.array([[np.nan if kind == 'virtual' else v[4], *v[5:]]
                      for v in details if v[0]==kind], float)
        t, x, y = z.T
        if kind == 'virtual':
            before = after = ['','','']
            delta = ''
        else:
            before, after = stats(x-t), stats(y-t)
            delta = after[0] - before[0]
        summaries.append([kind,'all',len(t),*before,*after,delta,*stats(y-x),'',''])
        print(kind, len(t), 'MAE P95 max', np.round(before+after,4) if kind!='virtual' else '',
              'shift',np.round(stats(y-x),4))

    out.mkdir(parents=True, exist_ok=True)
    for name, fields, data in (
        ('shape', 'group view count base_mae base_p95 base_peak candidate_mae candidate_p95 candidate_peak delta_mae shift_mae shift_p95 shift_peak worst_scan worst_side', summaries),
        ('samples','group view scan side reference baseline candidate',details),
        ('inputs', 'order file sha256', [[i,p.name,hashlib.sha256(p.read_bytes()).hexdigest()] for i,p in enumerate(inputs)])):
        with (out/(name+'.csv')).open('w',newline='',encoding='utf8') as f:
            writer = csv.writer(f)
            writer.writerow(fields.split())
            writer.writerows(data)


if __name__ == '__main__':
    compare(*map(Path, sys.argv[1:]))
