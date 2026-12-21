"""Check disposable, tagged Live captures at 100% display scale."""
from pathlib import Path
import sys
import numpy as np
from PIL import Image


def check(folder, mode, colors, equal, different):
    def read(i):
        with Image.open(folder / f'{mode}{i}.png') as image:
            return np.array(image.convert('RGB'))[115:-50]
    frames = [read(i) for i in range(len(colors))]
    for i, frame in enumerate(frames):
        r,g,b = frame.astype(np.int16).transpose(2,0,1)
        counts = [int(mask.sum()) for mask in ((g-r>60)&(b-r>60), (r-g>60)&(g-b>45),
                                                (r>180)&(g>160)&(g-b>80))]
        print(mode, i, *counts)
        expected = {'R':[True, True, False], 'X':[False, False, True],
                    '-':[False]*3}[colors[i]]
        if list(map(bool,counts)) != expected:
            raise ValueError(f'Unexpected colors in {mode} frame {i}')
    for i,j in equal + different:
        changed = int(np.count_nonzero((frames[i]!=frames[j]).any(axis=2)))
        print(mode,i,j,'changed pixels',changed)
        if bool(changed) != ((i,j) in different):
            raise ValueError(f'Unexpected comparison in {mode} frames {i} and {j}')


if __name__ == '__main__':
    target = Path(sys.argv[1])
    check(target, 'profile', 'RRRRRRRRXXXX',
          [(0,3),(0,7),(4,6),(8,11)], [(0,1),(1,2),(2,3),(3,4),(4,5),(8,9),(9,10)])
    check(target, 'guide', 'RX-RRX---RRRR',
          [(0,3),(4,9),(6,7),(0,10),(0,12)], [(0,11),(0,4),(2,8)])
    check(target, 'branch', 'RRRRRXX---XX-',
          [(0,4),(5,11),(6,10),(7,9)], [(0,1),(1,2),(2,3),(3,4),(7,8)])
