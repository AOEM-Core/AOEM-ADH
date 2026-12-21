"""Read the front rim guide and audit that arc on a closed F09 mesh.

Reference inputs require two continuous cyan strokes on a neutral image and
a dark line at each nasal endpoint. Stroke endpoints are inferred in pixels.
Heights increase upwards. Each projected track runs from nose to temple.
"""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from PIL import Image, ImageDraw, ImageFont
from scipy.ndimage import gaussian_filter
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'v73/studio'))
from historical_views import W, H, barycentric, raster, unit, require


def runs(columns):
    where = np.flatnonzero(columns)
    return [x for x in np.split(where, 1+np.flatnonzero(np.diff(where)>1)) if len(x)>8]


def parabola(t, y, width, dark=None):
    # Independent dark and blue intercepts; the two curves share slopes.
    A = np.vander(t, 3)
    if dark is not None:
        A = np.column_stack([A, dark])
    solution = least_squares(lambda x: A@x-y, np.linalg.lstsq(A, y, rcond=None)[0],
                             loss='soft_l1', f_scale=.6)
    a, b, c = solution.x[:3]
    require(solution.success and a>0 and 0<-b/(2*a)<1, 'No convex arc with an interior minimum')
    return dict(height_coeffs=[a/width, b/width, 0.], bottom_u=-b/(2*a), sag=a/(4*width),
                rise=(a+b)/width, slope_inner=b/width, slope_outer=(2*a+b)/width,
                nose_y_px=-c, dark_drop_px=-solution.x[3] if dark is not None else None,
                median_abs_residual_px=float(np.median(abs(solution.fun))),
                p95_abs_residual_px=float(np.percentile(abs(solution.fun), 95)))


def read(image):
    rgb = np.asarray(Image.open(image).convert('RGB'), float)
    red, green, blue = rgb.transpose(2, 0, 1)
    strength = np.minimum(green, blue)-red
    strokes = runs(strength.max(0)>=14)
    require(len(strokes)==2, 'Expected two cyan strokes on a neutral background')
    result = []
    for sign, span in zip((-1,1), strokes):
        # Limit dark detection to the eyelid. Ignore red hand marks.
        yy = np.nonzero(strength[:,span]>12)[0]
        start = max(0, yy.min()-14)
        stop = min(len(rgb), yy.max()+15)
        luma = rgb[start:stop].mean(2)
        luma[(red-green)[start:stop]>59] = np.inf
        dark_run = max(runs(luma.min(0)<90), key=lambda run: len(np.intersect1d(run,span)))
        inner = int(dark_run[0 if sign>0 else -1])
        strong = span[strength[:,span].max(0)>=25]
        outer = int(strong[-1 if sign>0 else 0])
        width = sign*(outer-inner)
        require(width>40, 'Check reference resolution and horizontal extent')
        x = np.arange(inner, outer+sign, sign)
        u = (x-inner)/(outer-inner)
        chroma = strength[start:stop,x]
        weights = np.maximum(0., chroma-8)**2
        cy = (np.arange(start,stop)@weights)/np.maximum(.01, weights.sum(0))
        use = chroma.max(0)>14
        minimum = start+luma[:,x].argmin(0)
        # Outer lash shadow merges with cyan at the temporal end.
        keep = (luma[:,x].min(0)<90) & (u<.8)
        require(use.sum()>.60*width and keep.sum()>.45*width, 'Weak rim evidence')
        fit = parabola(np.r_[u[use],u[keep]], -np.r_[cy[use],minimum[keep]], width,
                        np.r_[np.zeros(use.sum()),np.ones(keep.sum())])
        result.append(dict(sign=sign, inner_x=inner, outer_x=outer, width_px=width,
                           cyan_start_u=float(u[use][0]), cyan_end_u=float(u[use][-1]),
                           cyan_samples=int(use.sum()), dark_samples=int(keep.sum()),
                           cyan_only=parabola(u[use],-cy[use],width), joint=fit))
    return result


def render(p, triangles, total_skin, upper):
    # Front orthographic rays, with fixed clay lighting from the front review.
    # Project both eyes and the whole head. No back-face or depth culling.
    centre = .5*(upper[0]+upper[-1])
    scale = (W-160)/abs(upper[-1,0]-upper[0,0])
    plane = (p[:,:2]-centre[:2])*[scale,-scale]+[W/2,H/2]
    # raster takes the maximum value. A positive offset keeps every hit.
    tri = np.c_[plane,p[:,2]-p[:,2].min()+1.][triangles]
    z, idx, _ = raster(tri,total_skin)
    pix = np.flatnonzero(z)
    face = idx[pix]
    x, y = pix%W, pix//W
    bary = np.stack(barycentric(tri,face,x,y),1)
    vert = np.zeros_like(p)
    a,b,c = p[triangles].transpose(1,0,2)
    cross = np.cross(b-a,c-a)
    for col in triangles.T:
        np.add.at(vert,col,cross)
    n = unit(np.einsum('ij,ijk->ik',bary,unit(vert)[triangles[face]]))
    n[n[:,2]<0] *= -1
    lum = np.zeros(W*H)+216.
    lum[pix] = np.clip(163+83*(n@[-.35,.58,.73]),65,248)
    return gaussian_filter(lum.reshape(H,W),.045*scale), scale, centre, idx.reshape(H,W)>=total_skin


def visible(p, faces, split, upper, lower):
    clay, scale, c, eye = render(p, faces, split, upper)
    x = np.linspace(upper[0,0],upper[-1,0],401)
    up = np.interp(x,*upper[np.argsort(upper[:,0]),:2].T)
    lo = np.interp(x,*lower[np.argsort(lower[:,0]),:2].T)
    col = np.rint((x-c[0])*scale+W/2).astype(int)
    yy = c[1]-(np.arange(H)-H/2)/scale
    window = (yy[:,None]>=np.minimum(up,lo)-.28)&(yy[:,None]<=np.maximum(up,lo)+.28)
    require(window.any(0).all(), 'Projection misses the lid strip')
    sample = np.where(window,clay[:,col],np.inf)
    line = sample.argmin(0)
    ix = np.arange(len(col))
    edge = ~window[line-1,ix] | ~window[line+1,ix]
    return np.stack((x,yy[line]),1), dict(mm_per_sample=1./scale,
             window_edge_hits=int(edge.sum()), exposed_samples=int(eye[line,col].sum()),
             median_intensity=float(np.median(clay[line,col])))


def measure(track, ref):
    x, y = track[:,:2].T
    width = abs(x[-1]-x[0])
    u = (x-x[0])/(x[-1]-x[0])
    require(np.all(np.diff(u)>0), 'Projected rim doubles back')
    lift = (y-y[0])/width
    grid = np.linspace(0.,1.,401)
    values = np.interp(grid,u,lift)
    a,b,_ = ref['joint']['height_coeffs']
    goal = a*grid**2+b*grid
    error = values-goal
    error -= np.median(error)
    slopes = np.diff(values[::40])*10.
    fitted = a*(2*grid[20::40])+b
    degrees = np.degrees(abs(np.arctan(slopes)-np.arctan(fitted)))
    return dict(width_mm=float(width), bottom_u=float(u[y.argmin()]),
                bottom_y_mm=float(y.min()), sag=float((lift[-1]*u-lift).max()),
                rise=float(lift[-1]), slope_deciles=slopes.tolist(),
                arc_mae_mm=float(abs(error).mean()*width),
                arc_peak_mm=float(abs(error).max()*width),
                mean_angle_deg=float(degrees.mean()), max_angle_deg=float(degrees.max()),
                u=u.tolist(), lift=lift.tolist())


def inspect(path, refs):
    with np.load(path, allow_pickle=False) as f:
        require(int(f['frame'])==9, 'Expected F09')
        p, q = f['world_mm'].astype(float), f['q']
        faces = np.vstack([q[:,[0,1,2]], q[:,[0,2,3]], f['extra']])
        result = []
        for ref in refs:
            def near(rows):
                hits = rows[p[rows[:,0],0]*ref['sign']>0]
                require(len(hits)==1,'Expected one track per eye')
                return p[hits[0]]
            upper = near(f['charts'][:,0])
            lower = near(f['lower'][:,0])
            seam = near(f['contact'][0].reshape(2,-1))
            line, info = visible(p,faces,2*len(q),upper,lower)
            result.append(dict(sign=ref['sign'], U0=measure(upper,ref),
                               contact=measure(seam,ref), dark=measure(line,ref), dark_info=info))
    return result

def chart(path, refs, before, after, font, label, previous):
    s = 2
    canvas = Image.new('RGB',(1580*s,1100*s),'#0f1928')
    draw = ImageDraw.Draw(canvas)
    fonts = {n: ImageFont.truetype(str(font),n*s) for n in (16,18,20,22,30)}
    pale, dim = '#e6edf6', '#aebfd3'
    ref_ink, old_ink, new_ink = '#7cbeff', '#fbaf66', '#54e4bc'
    def text(x,y,string,size=18,ink=pale,anchor='lt'):
        draw.text((x*s,y*s),string,font=fonts[size],fill=ink,anchor=anchor)
    def line(points, colour, thick=2):
        draw.line([(round(x*s),round(y*s)) for x,y in points],fill=colour,width=round(thick*s),joint='curve')
    text(28,22,'闭眼正面   /   睑缘与眼缝的走向',30)
    for x, name, ink in ((774,'参考图拟合弧',ref_ink),(1046,previous,old_ink),(1280,label,new_ink)):
        line([(x,38),(x+48,38)],ink,3)
        text(x+64,29,name,20,ink)
    text(28,78,'各曲线按自身眼宽等比缩放，竖向平移到最接近参考弧的位置。弧底位置从内眼角向外量，圆点标在最低处。',20,dim)
    grid = np.linspace(0.,1.,401)
    for i, ref in enumerate(refs):
        x = 22+i*778
        sign = ref['sign']
        joint = ref['joint']
        goal = np.polyval(joint['height_coeffs'],grid)
        bottom = joint['bottom_u']
        text(x+8,128,'画面左侧' if i==0 else '画面右侧',22)
        text(x+165,130,f"参考弧底  {100*bottom:.1f}%    弦高占宽  {100*joint['sag']:.1f}%    颞端上升  {100*joint['rise']:.1f}%",18,ref_ink)
        for j, (key, name) in enumerate((('U0','上睑外缘 U0'),('dark','白模暗线'),('contact','接触边投影'))):
            y = 170+278*j
            draw.rounded_rectangle((x*s,y*s,(x+755)*s,(y+264)*s),radius=14*s,fill='#172638')
            text(x+18,y+17,name,20)
            text(x+737,y+18,'弧底位置    /    平均形差    /    平均角差',16,dim,'rt')
            xx = x+377+sign*(grid-.5)*682
            anchor = y+104
            for tick in np.linspace(0,1,5):
                tx = x+377+sign*(tick-.5)*682
                line([(tx,y+50),(tx,y+186)],'#2e4258',1)
            for dy in (-.05,0.,.05):
                ty = anchor-dy*682
                line([(x+36,ty),(x+718,ty)],'#2e4258',1)
            def trace(value, u, colour, width=2.25):
                yy = anchor-value*682
                line(zip(xx,yy),colour,width)
                cx,cy = np.interp(u,grid,xx),np.interp(u,grid,yy)
                draw.ellipse(((cx-4)*s,(cy-4)*s,(cx+4)*s,(cy+4)*s),fill=colour)
            def plot(track, colour, version, ty):
                curve = np.interp(grid,track['u'],track['lift'])
                trace(curve-np.median(curve-goal),track['bottom_u'],colour)
                text(x+228,ty,version,16,colour)
                text(x+737,ty,f"{100*track['bottom_u']:.1f}%      {track['arc_mae_mm']:.3f} mm      {track['mean_angle_deg']:.2f}°",18,colour,'rt')
            plot(before[i][key],old_ink,previous,y+202)
            trace(goal,bottom,ref_ink,3.5)
            plot(after[i][key],new_ink,label,y+232)
            text(x+27,y+204,'颞侧' if i==0 else '鼻侧',16,dim)
            text(x+161,y+204,'鼻侧' if i==0 else '颞侧',16,dim)
            line([(x+78,y+211),(x+146,y+211)],dim,1)
            tx = x+112+sign*34
            line([(tx-sign*5,y+207),(tx,y+211),(tx-sign*5,y+215)],dim,1)
    text(28,1021,'参考图的蓝色在内眼角渐淡。拟合时蓝线与暗线共用曲率和两端斜率，分别估计高度。白模暗线取正面第一层皮肤的局部亮度最低处。',18,dim)
    text(28,1056,'平均形差采用模型毫米，平均角差取沿眼宽十等分的弦方向。接触边可能被遮挡。图示仅比较正面投影，深度和侧视弧线需另查。',18,dim)
    canvas.resize((1580,1100),Image.Resampling.LANCZOS).save(path)


def main(args):
    require(not args.out.exists(),'Use a fresh output directory')
    refs = read(args.reference)
    old, new = (inspect(p,refs) for p in (args.baseline,args.candidate))
    result = dict(reference=refs, previous=old, candidate=new, labels=[args.previous,args.label],
                  orientation='Front orthographic, horizontal u from nose to temple. '
                  'Sign -1 is left on the image, +1 is right. Heights increase up. '
                  'Each track uses its first and last projected x as endpoints.',
                  guide='Cyan fades at the nose. Joint fit uses a soft-L1 quadratic with separate '
                  'intercepts for blue strength centroids and dark pixels. Endpoint slopes are '
                  'derivatives of the fitted curves. Blue-only fit uses the same width.',
                  mesh='Each track uses sample minimum for bottom_u. Sag is maximum vertical '
                  'distance below its endpoint chord divided by width. Rise is temporal minus '
                  'nasal height divided by width. Arc errors remove the median vertical offset '
                  'to the fitted reference at 401 equal-x samples. Angle errors use ten chord slopes.',
                  visibility='Contact edge and U0 are projections regardless of visibility. '
                  'Dark is minimum luminance on the frontmost clay surface across 401 columns '
                  'within the U0 to L0 strip plus 0.28 mm above and below. Sensitive to light, '
                  'sampling and search bounds. Dark_info counts extrema at the window edge.')
    args.out.mkdir(parents=True, exist_ok=False)
    chart(args.out/'front_arc.png',refs,old,new,args.font,args.label,args.previous)
    (args.out/'front_arc.json').write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf8')
    for ref, a, b in zip(refs,old,new):
        print('sign',ref['sign'],'joint fit',ref['joint'])
        for k in ('U0','dark','contact'):
            print(k,'bottom, sag, rise, MAE, mean angle')
            for m in (a,b):
                print(*[round(m[k][v],5) for v in ('bottom_u','sag','rise','arc_mae_mm','mean_angle_deg')])
        print('candidate visibility',b['dark_info'])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ('reference','baseline','candidate','out'):
        parser.add_argument(k,type=Path)
    parser.add_argument('--font',type=Path,required=True)
    parser.add_argument('--previous',default='74C')
    parser.add_argument('--label',default='74')
    main(parser.parse_args())
