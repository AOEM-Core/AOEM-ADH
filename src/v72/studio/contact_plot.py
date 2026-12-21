"""Orthographic comparison of measured lid-contact chains. No smoothing."""
from pathlib import Path
import sys,csv
import numpy as np
from PIL import Image, ImageDraw, ImageFont

def draw(paths, folder, font):
    models = []
    for path in paths:
        with np.load(path) as data:
            idx = data['contact']
            if len(models) and not np.array_equal(idx,ref):
                raise ValueError('Mismatched seam order')
            ref = idx.copy()
            a,b = data['world_mm'][idx]
            if np.max(np.linalg.norm(a-b,axis=1))>1.e-4 or np.intersect1d(*idx).size:
                raise ValueError('Not a sealed pair of distinct edges')
            edges = {tuple(sorted(e)) for e in data['cage'].tolist()}
            for chain in np.split(idx[0],2):
                if not all(tuple(sorted(e)) in edges for e in zip(chain,chain[1:])):
                    raise ValueError('Missing cage segment')
            models.append(a.reshape(2,-1,3))
    p = np.array(models)
    delta = p[1]-p[0]
    distance = np.linalg.norm(delta,axis=2)
    with (folder/'contact.csv').open('x',newline='') as f:
        w = csv.writer(f)
        w.writerow(['side_from_viewer','sample_from_medial','v09_x','v09_y','v09_z',
                    'v13_x','v13_y','v13_z','dx','dy','dz','distance'])
        for side in (0,1):
            for i in range(p.shape[2]):
                w.writerow([('left','right')[side],i,*p[0,side,i],*p[1,side,i],
                            *delta[side,i],distance[side,i]])
    W,H=1552,1048
    bg,card,light,muted,grid = '#101a29','#18273a','#f3f7fc','#acc0d4','#33465a'
    gold,teal='#f9c368','#4de0c9'
    page=Image.new('RGB',(2*W,2*H),bg)
    g=ImageDraw.Draw(page)
    def text(x,y,val,size=19,color=light,anchor='lt'):
        g.text((x*2,y*2),val,fill=color,anchor=anchor,font=ImageFont.truetype(str(font),size*2))
    def line(points,color,width=1):
        g.line([tuple(pt) for pt in np.asarray(points)*2],fill=color,width=int(width*2),joint='curve')
    def marker(x,y,col,r=5):
        g.ellipse((2*(x-r),2*(y-r),2*(x+r),2*(y+r)),fill=bg,outline=col,width=5)
    text(42,32,'闭眼接触线    /    两版母模的差异',34)
    text(42,91,'取自同一闭眼姿态的 150 对上下睑顶点，两份候选分别沿用各自母模的接触位置。',19,muted)
    for x,name,col in [(1070,'V09B',gold),(1312,'V13',teal)]:
        line([(x,54),(x+55,54)],col,4)
        text(x+69,42,name,25,col)
    text(1512,91,'同尺度正交投影   /   每格 2 模型毫米',18,muted,'rt')
    for side in (0,1):
        left = 34+side*752
        g.rounded_rectangle((left*2,278,(left+732)*2,1940),radius=31,fill=card)
        i=distance[side].argmax()
        dx,dy,dz=delta[side,i]
        text(left+25,161,['画面左眼','画面右眼'][side],25)
        text(left+704,165,'最大空间差   %.3f mm'%distance[side,i],21,light,'rt')
        for row,(axis,origin,top,bottom) in enumerate([(1,-4,252,460),(2,77,572,884)]):
            text(left+25,top-43,'正面    /    上下位置' if row==0 else '俯视    /    前后位置',19,muted)
            text(left+704,top-43,'向上 ↑' if row==0 else '向前 ↑',17,muted,'rt')
            mid=left+366
            cy=(top+bottom)/2
            for x in np.arange(mid-312,mid+313,52):
                line([(x,top),(x,bottom)],grid)
            for y in np.arange(top,bottom+1,52):
                line([(mid-312,y),(mid+312,y)],grid)
            xy = p[:,side,:,[0,axis]].transpose(1,2,0)
            xy = (xy-np.array([28*(-1 if side==0 else 1),origin]))*[26,-26]+[mid,cy]
            for j in range(0,xy.shape[1],5):
                line(xy[:,j],'#64768b',1.1)
            line(xy[:,i],light,2)
            for chain,col in zip(xy,(gold,teal)):
                line(chain,col,3)
                marker(*chain[i],col)
            a,b=('外眼角','内眼角') if side==0 else ('内眼角','外眼角')
            text(left+53,bottom+10,a,16,muted)
            text(left+679,bottom+10,b,16,muted,'rt')
        vertical = '低' if dy<0 else '高'
        axial = '靠后' if dz<0 else '靠前'
        text(left+26,930,f'标记点   /   V13 比 V09B {vertical} {abs(dy):.2f} mm，{axial} {abs(dz):.2f} mm',19,teal)
    text(40,995,'圆点标记每侧三维差值最大的同名点。细线连接两版对应位置，图中没有放大局部差距。',18,muted)
    page.resize((W,H),Image.Resampling.LANCZOS).save(folder/'contact.png')


if __name__=='__main__':
    draw(sys.argv[1:3],Path(sys.argv[3]),sys.argv[4])
