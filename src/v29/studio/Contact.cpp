#include "Rig.h"
// Project both surfaces onto the plane perpendicular to the separation axis.
struct FacePatch{
 int a,b,c;
 float x,y,u,v,s,t,inv,lo,hi,bottom,top;
};
static V axes(V v,int axis){
 if(axis==1)return {v.X,v.Z,v.Y};
 return v;
}
static void separate(std::vector<V>& mesh,const std::vector<unsigned>& tris,const QByteArray& masks,
                    int front,int back,int axis,float margin,float limit,int region){
 auto match=[&](int i,int bit){
  auto p=mesh[i];
  if(!(unsigned(masks[i])&bit))return false;
  if(region==0)return abs(p.X)<85&&abs(p.Y)<39&&p.Z>-27;
  if(region==1)return abs(p.X)<76&&p.Y< -50&&p.Y> -156&&p.Z>-15;
  return true;
 };
 std::vector<FacePatch> patches;
 // Buckets on the first coordinate reduce triangle searches.
 std::array<std::vector<int>,160> bins;
 auto slot=[](float x){return std::clamp(int((x+160)*.5f),0,159);};
 for(int k=0;k<tris.size();k+=3){
  int i=tris[k],j=tris[k+1],l=tris[k+2];
  if(!match(i,back)||!match(j,back)||!match(l,back))continue;
  auto a=axes(mesh[i],axis),b=axes(mesh[j],axis),c=axes(mesh[l],axis);
  V d=b-a,e=c-a;
  float det=d.X*e.Y-d.Y*e.X;if(fabsf(det)<1e-6f)continue;
  FacePatch q{i,j,l,a.X,a.Y,d.X,d.Y,e.X,e.Y,1/det,std::min({a.X,b.X,c.X}),std::max({a.X,b.X,c.X}),std::min({a.Y,b.Y,c.Y}),std::max({a.Y,b.Y,c.Y})};
  for(int x=slot(q.lo);x<=slot(q.hi);x++)bins[x].push_back(int(patches.size()));
  patches.push_back(q);
 }
 for(int i=0;i<mesh.size();i++){
  if(!match(i,front))continue;
  V p=axes(mesh[i],axis);float move=0;
  for(int id:bins[slot(p.X)]){
   auto& f=patches[id];if(p.X<f.lo||p.X>f.hi||p.Y<f.bottom||p.Y>f.top)continue;
   float x=p.X-f.x,y=p.Y-f.y;
   float u=(x*f.t-y*f.s)*f.inv,v=(f.u*y-f.v*x)*f.inv;
   if(u<0||v<0||u+v>1)continue;
   float z=(1-u-v)*axes(mesh[f.a],axis).Z+u*axes(mesh[f.b],axis).Z+v*axes(mesh[f.c],axis).Z;
   float depth=z+margin-p.Z;
   if(depth>0&&depth<limit)move=std::max(move,depth);
  }
  if(axis==1)mesh[i].Y+=move;else mesh[i].Z+=move;
 }
}
static float crossXZ(V a,V b){return a.X*b.Z-a.Z*b.X;}
struct Segment{int i,j;};
namespace {
struct Patch29{
 unsigned id[3];
 V lo,hi;
};
bool resolve29(std::vector<V>& v,const Patch29& a,const Patch29& b,int pass){
 const auto& i=a.id;const auto& j=b.id;
 V p[]={v[i[0]],v[i[1]],v[i[2]]},q[]={v[j[0]],v[j[1]],v[j[2]]};
 V d[]={p[1]-p[0],p[2]-p[1],p[0]-p[2]},e[]={q[1]-q[0],q[2]-q[1],q[0]-q[2]};
 V shift{};float best=1e9f;
 auto axis=[&](V n){
  float nn=dot3(n,n);if(nn<1e-12f)return true;
  float x=dot3(n,p[1]-p[0]),y=dot3(n,p[2]-p[0]);
  float u=dot3(n,q[0]-p[0]),w=dot3(n,q[1]-p[0]),z=dot3(n,q[2]-p[0]);
  float left=std::max({0.f,x,y})-std::min({u,w,z});
  float right=std::max({u,w,z})-std::min({0.f,x,y});
  if(left<0||right<0)return false;
  float s=left<right?-left:right;
  if(s*s<best*nn){best=s*s/nn;shift=n*(s/nn);}
  return true;
 };
 auto na=d[0].cross(d[1]),nb=e[0].cross(e[1]);
 if(!axis(na)||!axis(nb))return false;
 for(V h:d)for(V k:e)if(!axis(h.cross(k)))return false;
 for(V h:d)if(!axis(na.cross(h)))return false;
 for(V h:e)if(!axis(nb.cross(h)))return false;
 if(best<1e-15f||best>4.f)return false;
 shift=shift*std::min((pass<4?.58f:.89f)+(pass<4?.001f:.008f)/sqrtf(best),.16f/sqrtf(best));
 float low=1e9f,high=-1e9f;
 for(int k=0;k<3;k++){low=std::min(low,dot3(p[k],shift));high=std::max(high,dot3(q[k],shift));}
 float radius=sqrtf(dot3(shift,shift))*(.03f+sqrtf(best));
 for(int k=0;k<3;k++){
  if(dot3(p[k],shift)<=low+radius)v[i[k]]+=shift;
  if(dot3(q[k],shift)>=high-radius)v[j[k]]-=shift;
 }
 return true;
}
// Broad phase in local facial space. Collect the nearby faces before relaxation.
void relax29(std::vector<V>& v,const std::vector<unsigned>& tris,const QByteArray& m){
 std::array<std::vector<int>,48*54> grid;
 std::vector<Patch29> skin;skin.reserve(4500);
 std::vector<std::pair<int,int>> close;close.reserve(30000);
 auto col=[](float x){return std::clamp(int((x+96)*.25f),0,47);};
 auto row=[](float y){return std::clamp(int((y+165)*.25f),0,53);};
 for(int k=0;k<tris.size();k+=3){
  auto i=tris[k],j=tris[k+1],l=tris[k+2];
  if(!(m[i]&m[j]&m[l]&1))continue;
  auto a=v[i],b=v[j],c=v[l];
  if(a.Z< -26||a.Y>31||a.Y< -146||fabsf(a.X)>80)continue;
  Patch29 f{{i,j,l},{std::min({a.X,b.X,c.X}),std::min({a.Y,b.Y,c.Y}),std::min({a.Z,b.Z,c.Z})},
                    {std::max({a.X,b.X,c.X}),std::max({a.Y,b.Y,c.Y}),std::max({a.Z,b.Z,c.Z})}};
  int id=int(skin.size());skin.push_back(f);
  constexpr float r=.45f;
  int x0=col(f.lo.X-r),y0=row(f.lo.Y-r);
  for(int x=x0;x<=col(f.hi.X+r);x++)for(int y=y0;y<=row(f.hi.Y+r);y++){
   auto& cell=grid[x+48*y];
   for(int t:cell){
    auto& g=skin[t];
    if(f.lo.Z>g.hi.Z+r||g.lo.Z>f.hi.Z+r||f.lo.X>g.hi.X+r||g.lo.X>f.hi.X+r||f.lo.Y>g.hi.Y+r||g.lo.Y>f.hi.Y+r)continue;
    if(x!=std::max(x0,col(g.lo.X-r))||y!=std::max(y0,row(g.lo.Y-r)))continue;
    bool adjacent=false;for(auto h:g.id)adjacent|=h==i||h==j||h==l;
    if(!adjacent)close.emplace_back(id,t);
   }
   cell.push_back(id);
  }
 }
 std::vector<V> initial=v;
 std::vector<unsigned char> moved(v.size());
 for(int pass=0;pass<36;pass++){
  int count=0;
  for(auto [a,b]:close){
   if(pass){
    bool active=false;
    for(int k:skin[a].id)active|=moved[k];
    for(int k:skin[b].id)active|=moved[k];
    if(!active)continue;
   }
   if(resolve29(v,skin[a],skin[b],pass)){
    count++;
    for(int k:skin[a].id)moved[k]=1;
    for(int k:skin[b].id)moved[k]=1;
   }
  }
  // Project the oriented area onto a positive fraction of the input triangle.
  for(auto& face:skin){
   auto [i,j,k]=face.id;if(!moved[i]&&!moved[j]&&!moved[k])continue;
   auto n=(initial[j]-initial[i]).cross(initial[k]-initial[i]);
   float deficit=.15f*dot3(n,n)-dot3(n,(v[j]-v[i]).cross(v[k]-v[i]));
   if(deficit<=1e-12f)continue;
   V a=(v[j]-v[k]).cross(n),b=(v[k]-v[i]).cross(n),c=(v[i]-v[j]).cross(n);
   float t=deficit/(dot3(a,a)+dot3(b,b)+dot3(c,c)+1e-16f);
   v[i]+=a*t;v[j]+=b*t;v[k]+=c*t;moved[i]=moved[j]=moved[k]=1;
   count++;
  }
  if(!count)break;
 }
}
}
void EditorRig::protect(std::vector<V>& v)const{
 if(regions.size()!=N)return;
 // Restrict the lower dental arch as one rigid group only where opposing teeth overlap in XZ.
 QByteArray dent(N,0);auto trial=v;
 for(int i=0;i<N;i++)if((regions[i]&32)&&v[i].Z>0)dent[i]=(regions[i]&128)?2:1;
 separate(trial,tris,dent,1,2,1,.06f,2.5f,2);
 float opening=0;
 for(int i=0;i<N;i++)opening=std::max(opening,trial[i].Y-v[i].Y);
 opening=std::min(opening,1.f);
 if(opening>0)for(int i=0;i<N;i++)if(regions[i]&128)v[i].Y-=opening;
 auto base=v;
 separate(v,tris,regions,1,2|4,2,.55f,10,0);
 separate(v,tris,regions,1,32|64,2,.58f,10,1);
 // Spread contact corrections along surface edges, never across disconnected surfaces.
 auto spread=[&](int axis){
  std::vector<float> delta(N),next;
  for(int i=0;i<N;i++)delta[i]=axis==2?v[i].Z-base[i].Z:v[i].Y-base[i].Y;
  for(int it=0;it<8;it++){
   next=delta;
   for(int i=0;i<N;i++)if(fabsf(delta[i])>.001f){
    for(int j:edges[i]){
     if(axis==1&&((delta[i]>0&&(regions[j]&16))||(delta[i]<0&&(regions[j]&8))))continue;
     V d=base[i]-base[j];float b=fabsf(delta[i])-.32f*sqrtf(dot3(d,d));
     if(b>fabsf(next[j]))next[j]=copysignf(b,delta[i]);
    }
   }
   next.swap(delta);
  }
  for(int i=0;i<N;i++)if(axis==2)v[i].Z=base[i].Z+delta[i];else v[i].Y=base[i].Y+delta[i];
 };
 spread(2);
 std::vector<Segment> upper,lower;
 for(int k=0;k<tris.size();k+=3){
  int mask=regions[tris[k]]&regions[tris[k+1]]&regions[tris[k+2]];
  if(mask&24)for(int j=0;j<3;j++){
   int a=tris[k+j],b=tris[k+(j+1)%3];
   (mask&8?upper:lower).push_back({a,b});
  }
 }
 auto rest=v;
 separate(v,tris,regions,8,16,1,.055f,10,2);
 for(auto& p:v)p.Y=-p.Y;
 separate(v,tris,regions,16,8,1,.055f,10,2);
 for(int i=0;i<N;i++)v[i].Y=(rest[i].Y-v[i].Y)*.5f;
 for(auto a:upper)for(auto b:lower){
  auto p=v[a.i],q=v[b.i],u=v[a.j]-p,w=v[b.j]-q;
  float det=crossXZ(u,w);if(fabsf(det)<1e-7f)continue;
  float t=crossXZ(q-p,w)/det,s=crossXZ(q-p,u)/det;
  if(t<0||t>1||s<0||s>1)continue;
  float gap=.045f+q.Y+s*w.Y-p.Y-t*u.Y;
  if(gap<=0||gap>10)continue;
  float d=gap/((1-t)*(1-t)+t*t+(1-s)*(1-s)+s*s);
  v[a.i].Y+=(1-t)*d;v[a.j].Y+=t*d;v[b.i].Y-=(1-s)*d;v[b.j].Y-=s*d;
 }
 for(int i=0;i<N;i++)v[i].Y=std::clamp(v[i].Y,rest[i].Y-4.f,rest[i].Y+4.f);
 spread(1);
 separate(v,tris,regions,1,32|64,2,.62f,13,1);
 spread(2);
 relax29(v,tris,regions);
}
