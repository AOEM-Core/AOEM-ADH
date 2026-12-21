import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'v50/studio'))
from perspective import *

app,base,sel,old,prev,out=map(Path,sys.argv[1:])
v,skin,eye,g,group,ids=load(app,base,sel)
study=np.load(out/'evaluated.npz')
mm=float(study['mm'])
cams=list(csv.DictReader((prev/'camera.csv').open()))
obs={k:(uv,sig) for k,_,uv,sig in inputs(app,base,old)}
chart=json.loads((app/'socket.json').read_text())['chart']
rim=(ids>=0)&np.isin(ids,np.concatenate([ch[4][2] for ch in chart]))
with (out/'projection.csv').open('w',newline='') as file:
    writer=csv.writer(file)
    writer.writerow('version distance view side ring rim brow mean'.split())
    for label,x in [(46,v),(51,study['native'][0,0])]:
        for row in cams:
            k=row['view']
            if k[:2]!='01' and k[-2:] not in ('04','06'):continue
            c=np.array([float(row[t]) for t in ('cx','cy','scale','yaw','pitch','roll')])
            uv,sig=obs[k];d=float(row['mm'])
            err=camera(x[ids],c,mm/d if d else 0)[:,:2]-uv
            for side,sign in [('L',1),('R',-1)]:
                if sign*c[3]>60:continue
                vals=[np.linalg.norm(err[mask&(sig<4)&(sign*v[ids,0]>0)].mean(0)) for mask in [group=='globe',rim,group=='brows']]
                writer.writerow([label,d,k,side,*vals,np.mean(vals)])
rows=list(csv.DictReader((out/'projection.csv').open()))
for label in ('46','51'):
    result=[r for r in rows if r['version']==label and float(r['distance'])==2000]
    print(label,'profile mean',np.mean([float(r['mean']) for r in result if r['view']!='01_01']),'primary',[round(float(r['mean']),4) for r in result if r['view'].startswith('01')])
for name,key,n in [('intersection','new',84),('native_checks','affected_intersections',593)]:
    checks=list(csv.DictReader((out/(name+'.csv')).open()))
    assert len(checks)==n and not any(int(c[key]) for c in checks)
