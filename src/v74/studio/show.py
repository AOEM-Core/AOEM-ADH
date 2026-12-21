"""Publish reversible static comparisons to an isolated v74 Live inspector."""
from pathlib import Path
import hashlib
import struct
import sys
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v70/studio'))
from live_publish import packet,publish


def marked(path,label,mapping):
    with np.load(path,allow_pickle=False) as data:
        if not all(np.array_equal(data[k],mapping[k]) for k in ('q','extra','cage','counts','frame')):
            raise ValueError('Snapshot and guides use different topology or frame')
        contact = mapping['contact']
        hi,lo = data['world_mm'][contact]
        if np.max(np.linalg.norm(hi-lo,axis=1))>1.e-4 or np.intersect1d(*contact).size:
            raise ValueError('Expected two separate meeting edges')
        cage = {tuple(sorted(edge)) for edge in data['cage'].tolist()}
    tags = []
    def add(chain,tag):
        for i,j in zip(chain,chain[1:]):
            if tuple(sorted((i,j))) not in cage:
                raise ValueError('Guide leaves the original cage')
            tags.append((i,j,tag))
    charts = mapping['charts']
    if charts.ndim != 3 or charts.shape[0] != 2 or charts.shape[1] < 9 or charts.shape[2] != 73:
        raise ValueError('Incomplete upper lid charts')
    for grid in charts:
        for row,tag in ((0,1),(4,2),(8,2)):
            add(grid[row] if tag==1 else grid[row,11:69],tag)
    # The upper and lower contact paths occupy the same positions. Draw
    # one path once to avoid depth ties. Never bridge across the nose.
    for chain in np.split(contact[0],2):
        add(chain,3)
    raw = packet(path,label)
    sig,n,m,g = struct.unpack_from('<8sIII',raw)
    if sig!=b'ASRQUAD2' or g or len(tags)>4096:
        raise ValueError('Need an unmarked cage and valid guide count')
    offset = 84+n*12+m*16
    header = raw[:16]+struct.pack('<I',len(tags))+raw[20:52]
    body = raw[84:offset]+np.asarray(tags,dtype='<u4').tobytes()+raw[offset:]
    print(label,'guide counts',np.bincount(np.asarray(tags)[:,2])[1:])
    return header+hashlib.sha256(header+body).digest()+body


if __name__=='__main__':
    app,reference,trial = map(Path,sys.argv[1:4])
    with np.load(trial,allow_pickle=False) as data:
        mapping = dict(data)
    old = marked(reference,sys.argv[4],mapping)
    new = marked(trial,sys.argv[5],mapping)
    print(publish(app,old,baseline=True))
    print(publish(app,new))
