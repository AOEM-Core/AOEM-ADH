"""Atomic static geometry snapshots for the ASR Studio Live quad viewer."""
from pathlib import Path
import argparse
import hashlib
import os
import struct
import tempfile
import time

import numpy as np


def packet(path, label):
    if not (0 < len(label) <= 32 and label.isprintable() and label.isascii() and label.strip()):
        raise ValueError('Use 1-32 printable ASCII characters as a label')
    with np.load(path, allow_pickle=False) as data:
        v = data['fit']
        q = data['q']
        rows = data.get('rows')
    if v.ndim != 2 or v.shape[1] != 3 or not 4 <= len(v) <= 500000 or v.dtype.kind not in 'if':
        raise ValueError('Expected 4..500000 real XYZ vertices')
    if not np.isfinite(v).all() or np.abs(v.astype('float64')).max() > 2000:
        raise ValueError('Coordinates are invalid or outside the viewport range')
    if q.ndim != 2 or q.shape[1] != 4 or q.dtype.kind not in 'iu' or not 1 <= len(q) <= 500000:
        raise ValueError('Expected 1..500000 indexed quads')
    if q.min() < 0 or q.max() >= len(v) or (np.diff(np.sort(q, axis=1), axis=1) == 0).any():
        raise ValueError('Invalid quad indices')
    tagged = []
    if rows is not None and rows.shape == (2, 8, 40):
        edges = {tuple(sorted((int(i), int(j)))) for i, j in zip(q.ravel(), np.roll(q, 1, 1).ravel())}
        for eye in rows:
            for index in range(3):
                for i, j in zip(eye[index, 2:18], eye[index, 3:19]):
                    if rows.dtype.kind not in 'iu' or tuple(sorted((int(i), int(j)))) not in edges:
                        raise ValueError('Guide does not follow a quad edge')
                    tagged.append((i, j, 1 if index == 0 else 2))
    header = struct.pack('<8sIII32s', b'ASRQUAD1', len(v), len(q), len(tagged), label.encode('ascii'))
    body = v.astype('<f4').tobytes() + q.astype('<u4').tobytes() + np.asarray(tagged, dtype='<u4').tobytes()
    return header + hashlib.sha256(header + body).digest() + body


def publish(directory, payload, baseline=False):
    dest = directory / ('reference.asrq' if baseline else 'live.asrq')
    with tempfile.NamedTemporaryFile(dir=directory, delete=False) as tmp:
        scratch = Path(tmp.name)
        tmp.write(payload)
        tmp.flush()
        os.fsync(tmp.fileno())
    try:
        for attempt in range(10):
            try:
                os.replace(scratch, dest)
                return dest
            except PermissionError:
                if attempt == 9:
                    raise
                time.sleep(.025)
    finally:
        scratch.unlink(missing_ok=True)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('directory', type=Path)
    cli.add_argument('mesh', type=Path)
    cli.add_argument('label')
    cli.add_argument('--baseline', action='store_true')
    args = cli.parse_args()
    data = packet(args.mesh, args.label)
    print(publish(args.directory, data, args.baseline), args.label, data[52:60].hex())
