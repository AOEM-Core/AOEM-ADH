#include "Panel.h"
#include <queue>
QMap<int,float> Panel::influence(int seed,float radius)const{
 QMap<int,float> weights;
 std::vector<float> dist(Rig::N,1e9f);
 using Node=std::pair<float,int>;
 std::priority_queue<Node,std::vector<Node>,std::greater<Node>> pending;
 auto blocked=fixedVertices();
 auto boundary=[&](int id){return rig->regions.size()==Rig::N?(rig->regions[id]&24):0;};
 dist[seed]=0;pending.push({0,seed});
 while(!pending.empty()){
  auto [d,i]=pending.top();pending.pop();if(d>dist[i])continue;
  float u=1-d/radius,w=u*u*(3-2*u);
  for(int lock:doc.locks){
   V v=rig->base[i]-rig->base[rig->marks[lock]];
   w*=std::min(1.f,dot3(v,v)/16.f);
  }
  if(w>0&&!blocked.contains(i))weights[i]=w;
  for(int j:rig->edges[i]){
   if(blocked.contains(j))continue;
   if(rig->zones.size()==Rig::N){
    int z=rig->zones[seed],t=rig->zones[j];
    if((z==3)!=(t==3)||(z==1&&t==2)||(z==2&&t==1))continue;
   }
   if((boundary(seed)&8)&&(boundary(j)&16))continue;
   if((boundary(seed)&16)&&(boundary(j)&8))continue;
   V v=rig->base[j]-rig->base[i];float next=d+sqrtf(dot3(v,v));
   if(next<radius&&next<dist[j]){dist[j]=next;pending.push({next,j});}
  }
 }
 return weights;
}
void Panel::localDrag(int i,float x,float y,float scale,float radius,bool mirror,bool depth){
 if(!rig||i<0||i>=30||activePoint!=i||compare||locked(i)||scale<=0)return;
 static constexpr int partners[]={3,2,1,0,5,4,7,6,8,9,10,11,13,12,14,16,15,18,17,20,19,22,21,23,24,25,27,26,29,28};
 V delta=inverseView((depth?V{0,0,-y}:V{x,-y,0})*(1.f/scale),doc.a,cam);
 radius=qBound(3.f,radius,65.f);
 auto a=influence(rig->marks[i],radius);
 int j=partners[i];QMap<int,float> b;
 if(mirror&&i!=j&&!locked(j))b=influence(rig->marks[j],radius);
 if(mirror&&i==j)delta.X=0;
 QSet<int> keys;for(auto k:a.keys())keys.insert(k);for(auto k:b.keys())keys.insert(k);
 for(int k:keys){
  float l=a.value(k),r=b.value(k),m=std::max(l,r);
  V d={delta.X*m*(l-r)/(l+r),delta.Y*m,delta.Z*m};
  if(dot3(d,d)>1e-13f){doc.offsets[k]+=d;localChanged=true;}
 }
 sync();
}

int Panel::hit(float x,float y,float w,float h)const{
 float scale=qMin(w/340,h/410)*cam.zoom;
 if(scale<=0||!rig)return -1;
 x=(x-w/2)/scale-cam.dx;y=(h/2-y)/scale-cam.dy;
 auto v=rig->surface(doc.a,doc.combined(),cam,nullptr,guarded());
 int best=-1;float top=-1e9;
 for(int t=0;t<rig->tris.size();t+=3){
  int i=rig->tris[t],j=rig->tris[t+1],k=rig->tris[t+2];
  V p=v[i],a=v[j]-p,b=v[k]-p;
  float det=a.X*b.Y-a.Y*b.X;if(fabsf(det)<1e-8f)continue;
  float u=((x-p.X)*b.Y-(y-p.Y)*b.X)/det;
  float s=(a.X*(y-p.Y)-a.Y*(x-p.X))/det;
  if(u<0||s<0||u+s>1)continue;
  float z=p.Z+u*a.Z+s*b.Z;
  if(z>top){top=z;best=(1-u-s>=std::max(u,s))?i:u>=s?j:k;}
 }
 return best;
}
bool Panel::brushDown(int type,float x,float y,float w,float h){
 if(compare||type<1||type>5||doc.mix<.01f)return false;
 brushSeed=hit(x,y,w,h);if(brushSeed<0)return false;
 tool=type;beforeDrag=snapshot();painted=false;return true;
}
void Panel::dab(float x,float y,float dx,float dy,float w,float h,float radius){
 if(brushSeed<0)return;
 float scale=qMin(w/340,h/410)*cam.zoom;
 int seed=tool==1?brushSeed:hit(x,y,w,h);
 if(seed<0||scale<=0)return;
 auto weights=influence(seed,qBound(4.f,radius,56.f));
 float step=std::min(2.f,hypotf(dx,dy)/scale);
 V push=inverseView({dx/scale,-dy/scale,0},doc.a,cam);
 std::vector<V> normals;
 if(tool==2||tool==3){
  auto v=rig->surface(doc.a,doc.combined(),cam,nullptr,guarded());
  normals.resize(Rig::N);
  for(int t=0;t<rig->tris.size();t+=3){
   int i=rig->tris[t],j=rig->tris[t+1],k=rig->tris[t+2];
   V n=(v[j]-v[i]).cross(v[k]-v[i]);normals[i]+=n;normals[j]+=n;normals[k]+=n;
  }
 }
 auto src=doc.detail;
 for(auto it=weights.begin();it!=weights.end();++it){
  int i=it.key();V d=push;
  if(tool==2||tool==3){
   auto n=normals[i];
   float factor=normals[seed].Z<0?-1.f:1.f;
   d=inverseView(n,doc.a,cam)*(factor*(tool==2?.22f:-.22f)*step/std::max(.00001f,sqrtf(dot3(n,n))));
  }else if(tool==4){
   V mean{};auto& neighbors=rig->edges[i];
   if(neighbors.empty())continue;
   for(int j:neighbors)mean+=src.value(j);
   d=(mean*(1.f/neighbors.size())-src.value(i))*(step*.32f);
  }else if(tool==5)d=src.value(i)*(-step*.34f);
  d=d*it.value();
  if(dot3(d,d)>1e-12f){doc.detail[i]+=d;painted=true;}
 }
 sync();
}
void Panel::brushUp(bool cancel){
 if(brushSeed<0)return;
 brushSeed=-1;
 if(cancel||!painted){doc=beforeDrag.d;sync();return;}
 if(past.size()>95)past.removeFirst();
 past<<beforeDrag;future.clear();
 name=QString("Brush %1").arg(tool);
 emit historyChanged();sync();
}
