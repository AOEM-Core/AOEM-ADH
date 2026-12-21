"""Send head quads, true triangle eye surfaces and an optional control cage."""
from pathlib import Path
import argparse
import hashlib
import importlib.util
import struct

import numpy as np


source = Path(__file__).resolve().parents[2] / 'v69' / 'studio' / 'live_publish.py'
spec = importlib.util.spec_from_file_location("asr_quad_publisher", source)
legacy = importlib.util.module_from_spec(spec)
spec.loader.exec_module(legacy)
publish = legacy.publish


def packet(path, label):
    old = legacy.packet(path, label)
    with np.load(path, allow_pickle=False) as values:
        if 'extra' not in values and 'cage' not in values:
            return old
        n = len(values['fit'])
        q = values['q']
        extra = values.get('extra', np.empty((0, 3), dtype='int32'))
        cage = values.get('cage', np.empty((0, 2), dtype='int32'))
    for a, width, maximum in ((extra, 3, 500000), (cage, 2, 2000000)):
        if a.ndim != 2 or a.shape[1] != width or a.dtype.kind not in 'iu' or len(a) > maximum:
            raise ValueError('Invalid extra triangle or cage edge table')
        if len(a) and (a.min() < 0 or a.max() >= n or (np.diff(np.sort(a, axis=1), axis=1) == 0).any()):
            raise ValueError('Out-of-range or repeated index')
    if len(cage):
        def key(i, j):
            return np.minimum(i, j).astype('int64') * n + np.maximum(i, j).astype('int64')
        boundary = key(q.ravel(), np.roll(q, 1, axis=1).ravel())
        if not np.isin(key(*cage.T), boundary).all():
            raise ValueError('Cage must use edges present in the quad mesh')
    header = b'ASRQUAD2' + old[8:52]
    body = old[84:] + struct.pack('<II', len(extra), len(cage))
    body += extra.astype('<u4').tobytes() + cage.astype('<u4').tobytes()
    return header + hashlib.sha256(header + body).digest() + body


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('directory', type=Path)
    cli.add_argument('mesh', type=Path)
    cli.add_argument('label')
    cli.add_argument('--baseline', action='store_true')
    args = cli.parse_args()
    data = packet(args.mesh, args.label)
    print(publish(args.directory, data, args.baseline), args.label, data[52:60].hex())
