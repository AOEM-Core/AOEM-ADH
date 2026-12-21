"""Compare two static heads by coloring the same actual cage segments."""
from pathlib import Path
import hashlib
import struct
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v70/studio'))
from live_publish import packet,publish

def mark(path,label,charts):
    with np.load(path,allow_pickle=False) as a:
        order={tuple(sorted(pair)) for pair in a['cage'].tolist()}
    tags=[]
    for mesh in charts:
        for i in (0,4,8):
            row=mesh[i,16:58]
            for x,y in zip(row,row[1:]):
                if tuple(sorted((x,y))) not in order:
                    raise ValueError("Guide leaves the control cage")
                tags.append((x,y,1 if i==0 else 2))
    raw=packet(path,label)
    sig,n,m,g=struct.unpack_from('<8sIII',raw)
    if sig!=b'ASRQUAD2' or g or len(tags)>4096:
        raise ValueError('Need an unmarked cage packet')
    offset=84+n*12+m*16
    header=raw[:16]+struct.pack('<I',len(tags))+raw[20:52]
    body=raw[84:offset]+np.asarray(tags,dtype='<u4').tobytes()+raw[offset:]
    return header+hashlib.sha256(header+body).digest()+body

if __name__=='__main__':
    folder,source,trial=map(Path,sys.argv[1:4])
    with np.load(trial,allow_pickle=False) as a:
        charts=a['charts']
    ref=mark(source,sys.argv[4],charts)
    new=mark(trial,sys.argv[5],charts)
    print(publish(folder,ref,baseline=True))
    print(publish(folder,new))
