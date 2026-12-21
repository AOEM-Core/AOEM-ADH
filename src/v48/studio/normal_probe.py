"""Inward rays from fixed skin vertices to same-side lining triangles."""
from sections import *
from support import strips,terms
def probe(v,r,sign,j,k):
    i=r[k,j*sign]
    ids=F[(F==i).any(1)]
    a,b,c=v[ids].transpose(1,0,2)
    norm=np.cross(b-a,c-a).sum(0)
    norm/=np.linalg.norm(norm)
    if norm[2]>0:norm=-norm
    # Include inner return, exclude the front contact face.
    allowed=np.isin(F,r[:2].ravel()).all(1)
    rows=np.array(chart[0 if v[i,0]>0 else 1][0])
    if v[i,0]<0:rows=rows[:,(-np.arange(40))%40]
    local=np.concatenate([rows[:3,sign*np.arange(1,20)].ravel(),r[1,sign*np.arange(1,20)]])
    wall=F[(socket|allowed)&np.isin(F,local).all(1)]
    a,b,c=v[np.concatenate([wall,F[globe]])].transpose(1,0,2)
    e=b-a;f=c-a;h=np.cross(norm,f);det=(h*e).sum(1)
    det[abs(det)<1e-10]=np.nan
    s=v[i]-a;q=np.cross(s,e)
    u=(s*h).sum(1)/det;w=q@norm/det;t=(f*q).sum(1)/det
    ok=(u>=0)&(w>=0)&(u+w<=1)&(t>0)&(t<12)
    if not ok.any() or np.argmin(np.where(ok,t,np.inf))>=len(wall):return None
    end=v[i]+norm*t[ok].min()
    return v[i],end,float(t[ok].min())
if __name__=='__main__':
    for side,r,_ in strips(root):
        print(side)
        for s in [1,-1]:
            for j in [8,9,10]:
                for k in [4 if s>0 else 6]:
                    print(s,j,k,[round(p[2],2) if (p:=probe(v,r,s,j,k)) else None for v in frames])
