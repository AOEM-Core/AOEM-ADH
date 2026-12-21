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
}
