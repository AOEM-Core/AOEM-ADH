#include "Panel.h"
#include <queue>
QMap<int,float> Panel::influence(int seed,float radius)const{
 QMap<int,float> weights;
 std::vector<float> dist(Rig::N,1e9f);
 using Node=std::pair<float,int>;
 std::priority_queue<Node,std::vector<Node>,std::greater<Node>> pending;
 dist[seed]=0;pending.push({0,seed});
 while(!pending.empty()){
  auto [d,i]=pending.top();pending.pop();if(d>dist[i])continue;
  float u=1-d/radius,w=u*u*(3-2*u);
  for(int lock:doc.locks){
   V v=rig->base[i]-rig->base[rig->marks[lock]];
   w*=std::min(1.f,dot3(v,v)/16.f);
  }
  if(w>0)weights[i]=w;
  for(int j:rig->edges[i]){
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
