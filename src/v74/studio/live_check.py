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


def projected_mask(packet, height, width, yaw, pitch, focused, side):
    """Project the tagged snapshot independently, at screenshot pixel centres."""
    import struct
    if packet[:8] != b'ASRQUAD2':
        raise ValueError('Globe test requires two separate eye triangle sets')
    n,m,g = struct.unpack_from('<III', packet, 8)
    vertices = np.frombuffer(packet, '<f4', count=3*n, offset=84).reshape(-1,3).astype(float)
    pos = 84 + 12*n + 16*m
    tags = np.frombuffer(packet, '<u4', count=3*g, offset=pos).reshape(-1,3)
    pos += 12*g
    nt = struct.unpack_from('<I', packet, pos)[0]
    triangles = np.frombuffer(packet, '<u4', count=3*nt, offset=pos+8).reshape(-1,3)
    if side:
        triangles = triangles[(vertices[triangles,0]*side > 0).all(axis=1)]
    segment = vertices[tags[tags[:,2]==1,:2]].mean(axis=1)
    target = segment[segment[:,0]>0].mean(axis=0) if focused else np.array([0.,0.,-100.])
    y,p = np.radians([yaw,pitch])
    right = np.array([np.cos(y),0.,np.sin(y)])
    up = np.array([np.sin(y)*np.sin(p), np.cos(p), -np.cos(y)*np.sin(p)])
    scale = min(width/340, (height-104)/410)*(6.65 if focused else 2.2)
    xy = ((vertices-target) @ np.stack([right,-up]).T)*scale
    xy += [(width-1)/2, 60+(height-104-1)/2]
    mask = np.zeros((height,width), bool)
    # Rasterize triangles with integer centre coordinates. No analytic sphere.
    for i in range(0,len(triangles),1024):
        tri = xy[triangles[i:i+1024]]
        lo = np.maximum(np.ceil(tri.min(axis=1)).astype(int),0)
        hi = np.minimum(np.floor(tri.max(axis=1)).astype(int),[width-1,height-1])
        dx,dy = np.maximum(hi-lo+1,0).T
        counts = dx*dy
        face = np.repeat(np.arange(len(tri)), counts)
        ofs = np.arange(len(face))-(np.cumsum(counts)-counts)[face]
        x = lo[face,0] + ofs%dx[face]
        y = lo[face,1] + ofs//dx[face]
        a,b,c = tri.transpose(1,0,2)
        def signed(p,q):
            u,v = (q-p)[face].T
            return u*(y-p[face,1])-v*(x-p[face,0])
        values = np.stack([signed(a,b),signed(b,c),signed(c,a)])
        inside = (values.min(axis=0)>=0) | (values.max(axis=0)<=0)
        mask[y[inside],x[inside]] = True
    return mask


def check_globes(folder):
    def rgb(i):
        with Image.open(folder/f'globe{i}.png') as im:
            return np.asarray(im.convert('RGB'),dtype=np.int16)
    crop = np.s_[115:-50]
    for a,b in [(0,2),(4,8),(5,7),(11,13),(14,16),(17,23),(19,21),(24,26)]:
        if not np.array_equal(rgb(a)[crop],rgb(b)[crop]):
            raise ValueError(f'Globe frame {b} did not restore {a}')
    for a,b in [(4,5),(18,19),(19,20),(23,24)]:
        if np.array_equal(rgb(a)[crop],rgb(b)[crop]):
            raise ValueError(f'Globe frame {b} did not change from {a}')
    packet = (folder/'live.asrq').read_bytes()
    # Unlit cage, clay, both sides of the head, dense wire and contact.
    # Specify which anatomical side should be drawn, independent of viewer culling.
    for a,b,yaw,pitch,focused,side in [
            (0,1,-73,0,True,1),(3,4,-90,0,True,1),(6,5,-90,0,True,1),
            (10,9,-45,0,True,0),(11,12,0,0,False,0),(14,15,90,0,False,-1),
            (17,18,73,10.8,False,-1),(22,19,73,10.8,False,-1),
            (24,25,73,10.8,False,-1)]:
        base, overlay = rgb(a), rgb(b)
        height,width = base.shape[:2]
        mask = projected_mask(packet,height,width,yaw,pitch,focused,side)
        # Ignore a one-pixel border because the view uses four MSAA samples.
        neighbours = [np.roll(mask,(i,j),(0,1)) for i in (-1,0,1) for j in (-1,0,1)]
        inner = np.logical_and.reduce(neighbours)[crop]
        outer = np.logical_or.reduce(neighbours)[crop]
        base,overlay = base[crop],overlay[crop]
        changed = (base!=overlay).any(axis=2)
        outside = np.count_nonzero(changed & ~outer)
        # Stencil keeps the opaque guide strokes above the overlay.
        guides = np.ptp(base,axis=2)>25
        r,g,blue = base.transpose(2,0,1)
        cyan = (r<=1) & (abs(g-181)<=1) & (abs(blue-184)<=1)
        orange = (r>=251) & (abs(g-130)<=1) & (abs(blue-20)<=1)
        yellow = (r>=254) & (abs(g-214)<=1) & (abs(blue-20)<=1)
        opaque = cyan | orange | yellow
        if a==0 and not ((cyan & inner).any() and (orange & inner).any()):
            raise ValueError('Missing exposed upper guide colours')
        if a==24 and not (yellow & inner).any():
            raise ValueError('Missing exposed contact guide colour')
        covered = inner & ~guides
        def br(p):
            return p[:,:,2][covered]-p[:,:,0][covered]
        # B-R of the shader is .77 for every normal. This tests the actual
        # premultiplied result over the baseline, catching double blending.
        err = np.abs(br(overlay)-(.62*br(base)+.38*255*.77))
        print('globe',a,b,'checked',len(err),'outside',outside,
              'max blend error',round(err.max(initial=0),2))
        if len(err)<500 or outside or err.max(initial=0)>4:
            raise ValueError(f'Globe projection or alpha mismatch in frame {b}')
        if np.any(opaque & changed):
            raise ValueError(f'Overpainted guide in frame {b}')


if __name__ == '__main__':
    target = Path(sys.argv[1])
    check(target, 'profile', 'RRRRRRRRXXXX',
          [(0,3),(0,7),(4,6),(8,11)], [(0,1),(1,2),(2,3),(3,4),(4,5),(8,9),(9,10)])
    check(target, 'guide', 'RX-RRX---RRRR',
          [(0,3),(4,9),(6,7),(0,10),(0,12)], [(0,11),(0,4),(2,8)])
    check(target, 'branch', 'RRRRRXX---XX-',
          [(0,4),(5,11),(6,10),(7,9)], [(0,1),(1,2),(2,3),(3,4),(7,8)])


    check_globes(target)
