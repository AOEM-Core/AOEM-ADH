"""Cross-view sensitivity of registered globe depth. No mesh edits."""
from pathlib import Path
import json,sys,csv,numpy as np
app,sel,model,iris,output=map(Path,sys.argv[1:])
gnm=np.load(model)
groups=dict(zip(gnm['vertex_group_names'],gnm['vertex_groups'][:,np.load(sel)]>.5))
views=json.loads((app/'views.json').read_text())['views']
v=np.fromfile(app/'contacts.raw','<f4').reshape(26,2,-1,3)[0,1].astype(float)
with output.open('w',newline='') as file:
    writer=csv.writer(file)
    writer.writerow('side view yaw observation_x prediction_x residual_x residual_y sensitivity_z omitted_solution omitted_residual_x'.split())
    for side,marks in json.loads(iris.read_text(encoding='utf-8-sig')).items():
        ids=groups[side+'_eye']
        center=v[ids&groups['pupils']].mean(0)
        records=[]
        for view,(tx,ty) in marks.items():
            x,y,scale,yaw=views[view]['camera']
            c,s=np.cos(np.deg2rad(yaw)),np.sin(np.deg2rad(yaw))
            a,b,z=center
            if ty is None:
                assert abs(yaw)==90
                z=v[ids&groups['eye_exteriors'],2].max()
            px=x+(c*a+s*z)*scale/90
            records.append([side,view,yaw,tx,px,px-tx,'' if ty is None else y-b*scale/90-ty,s*scale/90])
        r,d=np.array([[row[5],row[7]] for row in records]).T
        def shift(index):return -(d[index]@r[index])/(d[index]@d[index])
        held=[]
        print(side,'X residuals',r.round(3),'depth only estimates',(-r[d!=0]/d[d!=0]).round(3))
        for i,row in enumerate(records):
            delta=shift(np.arange(len(r))!=i)
            held.append(r[i]+d[i]*delta)
            writer.writerow(row+[delta,held[-1]])
        t=shift(slice(None))
        print('full LS shift',round(t,3),'fixed / fitted / omitted RMS',np.sqrt(np.mean(np.square([r,r+d*t,held]),axis=1)).round(3))
