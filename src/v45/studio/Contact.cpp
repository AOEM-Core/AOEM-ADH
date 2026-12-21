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
 // Reuse the ordered subset while the set of touched vertices is stable.
 // A newly touched vertex invalidates the subset immediately, even mid-pass.
 std::vector<int> subset;
 bool valid=false;
 auto touch=[&](int k){if(!moved[k]){moved[k]=1;valid=false;}};
 for(int pass=0;pass<36;pass++){
  int count=0;
  bool collecting=pass&&!valid;
  if(collecting){subset.clear();valid=true;}
  int cursor=0;
  for(int index=0;index<int(close.size());++index){
   if(valid&&!collecting){
    if(cursor==int(subset.size()))break;
    index=subset[cursor++];
   }
   auto [a,b]=close[index];
   if(pass&&(!valid||collecting)){
    bool active=false;
    for(int k:skin[a].id)active|=moved[k];
    for(int k:skin[b].id)active|=moved[k];
    if(!active)continue;
    if(collecting)subset.push_back(index);
   }
   if(resolve29(v,skin[a],skin[b],pass)){
    count++;
    for(int k:skin[a].id)touch(k);
    for(int k:skin[b].id)touch(k);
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
   v[i]+=a*t;v[j]+=b*t;v[k]+=c*t;touch(i);touch(j);touch(k);
   count++;
  }
  if(!count)break;
 }
}
}
// A vertex-only projection misses intersections between a dental edge and the
// interior of a skin face. Evaluate the affine separation on the clipped polygon.
static bool cover30(std::vector<V>& v,const std::vector<unsigned>& tris,const QByteArray& masks){
 struct T{unsigned i,j,k;V p,d,e;float x0,x1,y0,y1,z0,z1;};
 auto face=[&](int k){
  unsigned i=tris[k],j=tris[k+1],l=tris[k+2];
  V p=v[i],q=v[j],r=v[l];
  return T{i,j,l,p,q-p,r-p,std::min({p.X,q.X,r.X}),std::max({p.X,q.X,r.X}),
    std::min({p.Y,q.Y,r.Y}),std::max({p.Y,q.Y,r.Y}),std::min({p.Z,q.Z,r.Z}),std::max({p.Z,q.Z,r.Z})};
 };
 auto bin=[](float x){return std::clamp(int((x+80)*.25f),0,39);};
 std::array<std::vector<int>,40> bins;
 std::vector<T> dental,skin;
 for(int k=0;k<tris.size();k+=3){
  int a=masks[tris[k]],b=masks[tris[k+1]],c=masks[tris[k+2]];
  if((a&96)&&(b&96)&&(c&96)){
   auto f=face(k);if(f.z1< -42)continue;
   for(int x=bin(f.x0);x<=bin(f.x1);x++)bins[x].push_back(int(dental.size()));
   dental.push_back(f);
  }else if(a&b&c&1){
   V p=v[tris[k]];
   if(p.Y< -60&&p.Y> -180&&p.Z> -42&&fabsf(p.X)<78)skin.push_back(face(k));
  }
 }
 auto cross=[](V a,V b){return a.X*b.Y-a.Y*b.X;};
 std::vector<float> move(v.size());
 for(auto s:skin){
  for(int x=bin(s.x0);x<=bin(s.x1);x++)for(int index:bins[x]){
   const T& t=dental[index];
   if(s.y0>t.y1||s.y1<t.y0||s.x0>t.x1||s.x1<t.x0||s.z0>t.z1+.25f||s.z1<t.z0-.15f||x!=bin(std::max(s.x0,t.x0)))continue;
   float low=1e8f,high=-1e8f;
   auto add=[&](float gap){low=std::min(low,gap);high=std::max(high,gap);};
   auto vertex=[&](const T& a,const T& b,float sign){
    float det=cross(b.d,b.e);if(fabsf(det)<1e-7f)return;
    for(V p:{a.p,a.p+a.d,a.p+a.e}){
     V d=p-b.p;float u=cross(d,b.e)/det,w=cross(b.d,d)/det;
     if(u>=0&&w>=0&&u+w<=1)add(sign*(d.Z-b.d.Z*u-b.e.Z*w));
    }
   };
   vertex(t,s,1);vertex(s,t,-1);
   V A[]={s.p,s.p+s.d,s.p+s.e},B[]={t.p,t.p+t.d,t.p+t.e};
   for(int i=0;i<3;i++)for(int j=0;j<3;j++){
    V u=A[(i+1)%3]-A[i],w=B[(j+1)%3]-B[j],d=B[j]-A[i];
    float det=cross(u,w);if(fabsf(det)<1e-7f)continue;
    float alpha=cross(d,w)/det,beta=cross(d,u)/det;
    if(alpha>=0&&alpha<=1&&beta>=0&&beta<=1)add(d.Z+beta*w.Z-alpha*u.Z);
   }
   float margin=(masks[t.i]&32)?.25f:0.f;
   if(low<=margin*.6f&&high>=-margin)for(auto i:{s.i,s.j,s.k})move[i]=std::max(move[i],std::min(high+(margin>0?.25f:.12f),3.f));
  }
 }
 bool moved=false;
 for(int i=0;i<v.size();i++)if(move[i]>0){v[i].Z+=move[i];moved=true;}
 return moved;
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
 // Bucket lower lip edges in X. Y updates never change bucket membership.
 // Iterate in original order so the sequential projection stays deterministic.
 std::array<std::vector<Segment>,48> lowerByX;
 auto bucket=[](float x){return std::clamp(int((x+96)*.25f),0,47);};
 for(auto b:lower){
  float x=v[b.i].X,w=v[b.j].X;
  for(int k=bucket(std::min(x,w)-.01f);k<=bucket(std::max(x,w)+.01f);k++)lowerByX[k].push_back(b);
 }
 for(auto a:upper){
  int left=bucket(std::min(v[a.i].X,v[a.j].X)),right=bucket(std::max(v[a.i].X,v[a.j].X));
  for(auto b:(left==right?lowerByX[left]:lower)){
  auto p=v[a.i],q=v[b.i],u=v[a.j]-p,w=v[b.j]-q;
  float det=crossXZ(u,w);if(fabsf(det)<1e-7f)continue;
  float t=crossXZ(q-p,w)/det,s=crossXZ(q-p,u)/det;
  if(t<0||t>1||s<0||s>1)continue;
  float gap=.045f+q.Y+s*w.Y-p.Y-t*u.Y;
  if(gap<=0||gap>10)continue;
  float d=gap/((1-t)*(1-t)+t*t+(1-s)*(1-s)+s*s);
  v[a.i].Y+=(1-t)*d;v[a.j].Y+=t*d;v[b.i].Y-=(1-s)*d;v[b.j].Y-=s*d;
 }
 }
 for(int i=0;i<N;i++)v[i].Y=std::clamp(v[i].Y,rest[i].Y-4.f,rest[i].Y+4.f);
 spread(1);
 separate(v,tris,regions,1,32|64,2,.62f,13,1);
 spread(2);
 for(int step=0;step<5;step++){if(!cover30(v,tris,regions))break;spread(2);}
 relax29(v,tris,regions);
 // Called with contactMutex held. Only reuse an exact match of all inputs
 // read by the tongue projection, including every dental triangle vertex.
 std::vector<V> inputs;
 inputs.reserve(oral.ids.size()+3*oral.dent.size());
 for(int i:oral.ids)inputs.push_back(v[i]);
 for(auto f:oral.dent){inputs.push_back(v[f.a]);inputs.push_back(v[f.b]);inputs.push_back(v[f.c]);}
 if(!inputs.empty()&&inputs.size()==oralInput.size()&&!std::memcmp(inputs.data(),oralInput.data(),inputs.size()*sizeof(V))){
  for(size_t k=0;k<oral.ids.size();k++)v[oral.ids[k]]=oralOutput[k];
 }else{
  oral.project(v);
  oralOutput.clear();
  for(int i:oral.ids)oralOutput.push_back(v[i]);
  oralInput=std::move(inputs);
 }
}



void EditorRig::closeLids(std::vector<V>& v,float strength,const std::array<V,3>& centers)const{
 // Sample projected lid borders along the existing guarded skin, in local coordinates.
 const auto reference=v;
 struct Strip{float low=-23,high=18;};
 Strip slices[2][51];
 for(size_t i=0;i<lines.size();i+=2){
  auto ia=lines[i],ib=lines[i+1];
  if(!(regions[ia]&regions[ib]&1))continue;
  V a=v[ia],b=v[ib];
  if(a.Z< -21||fabsf(a.Y)>30)continue;
  int side=a.X>0;
  a.X=fabsf(a.X);b.X=fabsf(b.X);
  if(a.X>b.X)std::swap(a,b);
  if(b.X-a.X<1e-5f)continue;
  for(int k=std::max(25,int(ceilf(a.X)));k<=75&&k<=b.X;k++){
   V p=a+(b-a)*((k-a.X)/(b.X-a.X));
   if(p.Z< -18)continue;
   auto& s=slices[side][k-25];
   if(p.Y< -7)s.low=std::max(s.low,p.Y);else s.high=std::min(s.high,p.Y);
  }
 }
 auto ramp=[](float t){t=std::clamp(t,0.f,1.f);return t*t*(3-2*t);};
 for(int i=0;i<N;i++){
  V& p=v[i];float x=fabsf(p.X);
  if(!(regions[i]&1)||x<=26||x>=74||p.Z< -26||fabsf(p.Y+7)>30)continue;
  int j=int(x)-25;float t=x-floorf(x);

  auto sample=[&](int k){
   auto list=slices[p.X>0];
   float a=list[k].low*.5f+(list[k-1].low+list[k+1].low)*.25f;
   float b=list[k].high*.5f+(list[k-1].high+list[k+1].high)*.25f;
   return Strip{a,b};
  };
  auto a=sample(j),b=sample(j+1);
  float lo=a.low+t*(b.low-a.low),hi=a.high+t*(b.high-a.high);
  float gap=hi-lo;
  if(gap<.01f)continue;
  float weight=ramp((x-25)/4)*ramp((75-x)/6)*ramp((p.Z+26)/9)*ramp((30-fabsf(p.Y+7))/18);
  float dy=(.42f-std::clamp((p.Y-lo)/gap,0.f,1.f))*std::min(gap,11.5f)*weight*strength*strength*1.02f;
  float inner=ramp((x-26)/4)*ramp((38-x)/5);
  float upper=ramp((p.Y+8)/4);
  float tuck=inner*upper*strength*strength*ramp((p.Z+9)/8)*ramp((16-p.Y)/15);
  float outer=ramp((x-57)/6)*ramp((72-x)/4)*upper*strength*strength*ramp((16-p.Y)/15)*weight;
  dy-=1.18f*tuck+.17f*outer;
  float mid=ramp((x-31)/6)*ramp((66-x)/6)*weight*strength*strength;
  p.Z+=.55f*tuck+.44f*mid*(1.f-upper);
  dy-=.06f*mid*upper;
  // Seal the depth-offset margins only during the final part of the blink.
  const float seal=ramp((strength-.66f)/.34f)*weight*ramp((x-32)/9)*ramp((62-x)/10);
  dy+=seal*(.12f-.54f*upper);
  p.Z+=dy*(1.f-p.Y-.5f*dy)/21.f;
  p.Y+=dy;
 }
 auto before=v;
 separate(v,tris,regions,1,6,2,.65f,8,0);
 for(int i=0;i<N;i++)v[i].Z=before[i].Z+(v[i].Z-before[i].Z)*ramp(strength*3);
 // Keep a lower bound on oriented patch area relative to the same pose before closure.
 struct Patch {int i,j,k;V normal;float sq;};
 std::vector<Patch> patches;
 for(int k=0;k<int(tris.size());k+=3){
  int a=tris[k],b=tris[k+1],c=tris[k+2];
  if(!(regions[a]&regions[b]&regions[c]&1))continue;
  V p=reference[a];
  if(fabsf(p.Y+7)>20||p.Z< -24||fabsf(p.X)>80||fabsf(p.X)<18)continue;
  V n=(reference[b]-p).cross(reference[c]-p);
  if(dot3(n,n)>1e-10f)patches.push_back({a,b,c,n,dot3(n,n)});
 }
 for(int step=0;step<12;step++){
  for(auto& p:patches){
   V& a=v[p.i];V& b=v[p.j];V& c=v[p.k];
   float deficit=.57f*p.sq-dot3((b-a).cross(c-a),p.normal);
   V axis=p.normal;
   if(deficit<=0){
    axis=(b-a).cross(c-a);
    float sq=dot3(axis,axis);
    if(sq<=3.61f*p.sq)continue;
    deficit=1.9f*sqrtf(sq*p.sq)-sq;
   }
   auto gb=(c-a).cross(axis),gc=axis.cross(b-a),ga=V{}-gb-gc;
   float factor=.82f*deficit/(dot3(ga,ga)+dot3(gb,gb)+dot3(gc,gc)+1e-14f);
   a+=ga*factor;b+=gb*factor;c+=gc*factor;
  }
 }
 // Carry both lid banks over a common anterior support surface, so
 // the contact line cannot be pushed behind the surrounding lid roll.
 // The radius is estimated from the globe rather than a screen contour.
 float radius[3]{};int count[3]{};
 for(int i:ocular){
  int e=eye[i];V d=v[i]-centers[e];
  if(d.Z<0){radius[e]+=sqrtf(dot3(d,d));count[e]++;}
 }
 for(int e:{1,2})radius[e]/=std::max(1,count[e]);
 for(int i=0;i<N;i++)if(regions[i]&1){
  V& p=v[i];int e=p.X>0?1:2;V q=p-centers[e];
  float r=radius[e];if(r<1)continue;
  float u=q.X/r,h=q.Y/r,w=q.Z/r;
  if(fabsf(u)>.98f||h<-.9f||h>.4f||w<.23f)continue;
  float band=ramp((h+.87f)/.39f)*ramp((.33f-h)/.50f)*ramp((.98f-fabsf(u))/.34f)*ramp((w-.23f)/.36f);
  float shell=sqrtf(std::max(0.f,1.19f*1.19f-u*u-h*h));
  float deficit=std::max(0.f,shell-w);
  p.Z+=.82f*r*band*ramp(strength)*deficit/(1+2*deficit);
 }
 relax29(v,tris,regions);
}


void EditorRig::openRims(std::vector<V>& v,float strength,const std::array<V,3>& centers)const{
 // Sample the outer envelope directly. Support the superior and inferior
 // folds independently without moving the globe or clipping the aperture.
 auto ramp=[](float t){t=std::clamp(t,0.f,1.f);return t*t*(3-2*t);};
 auto probe=v;
 separate(probe,tris,regions,1,6,2,6.f,12,0);
 float apex[3]{},radius[3]{};int count[3]{};
 for(int i:ocular){
  int e=eye[i];V d=v[i]-centers[e];
  apex[e]=std::max(apex[e],d.Z);
  if(d.Z<0){radius[e]+=sqrtf(dot3(d,d));count[e]++;}
 }
 for(int e:{1,2})radius[e]/=std::max(1,count[e]);
 for(int i=0;i<N;i++)if(regions[i]&1){
  V& p=v[i];int e=p.X>0?1:2;V q=p-centers[e];float r=radius[e];
  if(r<1||q.Z<.33f*r||fabsf(q.X)>.92f*r||fabsf(q.Y)>1.1f*r)continue;
  float u=q.X/r,h=q.Y/r,w=q.Z/r;
  float band=ramp((.92f-fabsf(u))/.44f)*ramp((w-.33f)/.49f)*ramp((1.1f-fabsf(h))/.54f);
  float target=apex[e]/r-.5f*u*u+.08f;
  float diff=std::max(0.f,target-w);
  // Retain the inner contact layer. Only roll the outer skin forward.
  float clearance=6.f-(probe[i].Z-p.Z);
  band*=ramp((clearance-.95f)/2.7f)*ramp((w-.72f)/.22f);
  p.Z+=r*band*(1-ramp(strength))*.84f*diff/(1+2*diff);
 }
}
