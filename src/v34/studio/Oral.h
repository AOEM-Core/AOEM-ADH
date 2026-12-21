#pragma once
#include "Core.h"
// Refit a fixed dental hierarchy per pose. All evaluation scratch is per call.
struct OralSurface{
 struct Face{unsigned a,b,c;};
 struct Cell{int begin,end,left=-1,right=-1;};
 struct Box{V lo{1e8f,1e8f,1e8f},hi{-1e8f,-1e8f,-1e8f};
  void include(V v){
   lo={std::min(lo.X,v.X),std::min(lo.Y,v.Y),std::min(lo.Z,v.Z)};
   hi={std::max(hi.X,v.X),std::max(hi.Y,v.Y),std::max(hi.Z,v.Z)};
  }
  bool hit(V p,V inv,float t)const{
   V a=lo-p,b=hi-p;
   float x=a.X*inv.X,y=a.Y*inv.Y,z=a.Z*inv.Z;
   float u=b.X*inv.X,w=b.Y*inv.Y,s=b.Z*inv.Z;
   return std::max({0.f,std::min(x,u),std::min(y,w),std::min(z,s)})<=
          std::min({t,std::max(x,u),std::max(y,w),std::max(z,s)});
  }
 };
 std::vector<Cell> nodes;
 std::vector<Face> dent,lingual;
 std::vector<int> ids,degree;
 std::vector<std::pair<int,int>> sides;
 static float dot(V a,V b){return a.X*b.X+a.Y*b.Y+a.Z*b.Z;}
 static float length(V a){return sqrtf(dot(a,a));}
 static float ramp(float t){return std::clamp(t,0.f,1.f);}
 int build(const std::vector<V>& v,int start,int end){
  int n=int(nodes.size());nodes.push_back({start,end});
  if(end-start<=6)return n;
  auto center=[&](Face f){return v[f.a]+v[f.b]+v[f.c];};
  Box box;for(int k=start;k<end;k++)box.include(center(dent[k]));
  V span=box.hi-box.lo;auto axis=[&](V d){return span.X>=std::max(span.Y,span.Z)?d.X:span.Y>span.Z?d.Y:d.Z;};
  int mid=(start+end)/2;
  std::nth_element(dent.begin()+start,dent.begin()+mid,dent.begin()+end,[&](Face a,Face b){return axis(center(a))<axis(center(b));});
  int l=build(v,start,mid),r=build(v,mid,end);
  nodes[n].left=l;nodes[n].right=r;return n;
 }
 template<class Bytes>void init(const Rig& rig,const Bytes& region,const Bytes& tongue){
  *this=OralSurface{};
  if(tongue.size()!=Rig::N||region.size()!=Rig::N)return;
  std::vector<int> local(Rig::N,-1);
  for(int i=0;i<Rig::N;i++)if(tongue[i]){local[i]=int(ids.size());ids.push_back(i);}
  degree.resize(ids.size());
  for(size_t t=0;t<rig.tris.size();t+=3){
   auto a=rig.tris[t],b=rig.tris[t+1],c=rig.tris[t+2];
   if((region[a]&96)&&(region[b]&96)&&(region[c]&96))dent.push_back({a,b,c});
   if(tongue[a]&&tongue[b]&&tongue[c]){
    lingual.push_back({a,b,c});
    for(int k=0;k<3;k++){
     int i=local[rig.tris[t+k]],j=local[rig.tris[t+(k+1)%3]];
     sides.emplace_back(std::min(i,j),std::max(i,j));
    }
   }
  }
  std::sort(sides.begin(),sides.end());sides.erase(std::unique(sides.begin(),sides.end()),sides.end());
  for(auto [i,j]:sides){degree[i]++;degree[j]++;}
  if(!dent.empty())build(rig.base,0,int(dent.size()));
 }
 void project(std::vector<V>& v)const{
  if(nodes.empty()||ids.empty())return;
  int n=int(ids.size());
  std::vector<Box> boxes(nodes.size());
  for(int i=int(nodes.size())-1;i>=0;i--){
   auto c=nodes[i];auto& box=boxes[i];
   if(c.left>=0){for(int j:{c.left,c.right}){box.include(boxes[j].lo);box.include(boxes[j].hi);}}
   else for(int k=c.begin;k<c.end;k++){auto f=dent[k];box.include(v[f.a]);box.include(v[f.b]);box.include(v[f.c]);}
  }
  std::vector<V> p(n),tmp(n),origin(n),rays(n);
  V ctr{};for(int i=0;i<n;i++){p[i]=v[ids[i]];ctr+=p[i];}ctr=ctr*(1.f/n);
  // Fair the underside around the midline, retaining lateral and dorsal detail.
  for(int step=0;step<3;step++){
   std::fill(tmp.begin(),tmp.end(),V{});
   for(auto [a,b]:sides){tmp[a]+=p[b];tmp[b]+=p[a];}
   for(int i=0;i<n;i++)if(degree[i])p[i]=(p[i]+tmp[i]*(1.f/degree[i]))*.5f;
  }
  V center{};
  for(int i=0;i<n;i++){
   V& q=v[ids[i]];V d=q-ctr;
   float w=ramp((16-fabsf(d.X))/7)*ramp((32-fabsf(d.Z-7))/8)*ramp((6-d.Y)/5);
   q+=(p[i]-q)*w;center+=q;
  }
  center=center*(1.f/n);center.Y+=2;
  std::vector<float> offset(n),len(n),edge;
  for(int i=0;i<n;i++){
   origin[i]=center;origin[i].Z+=.65f*(v[ids[i]].Z-center.Z);
   rays[i]=v[ids[i]]-origin[i];len[i]=length(rays[i]);
  }
  auto travel=[&](V o,V d){
   float radius=length(d);if(radius<9)return 0.f;
   d=d*(1.f/radius);
   auto reciprocal=[](float a){return fabsf(a)<1.e-10f?copysignf(1.e10f,a):1.f/a;};
   V inv{reciprocal(d.X),reciprocal(d.Y),reciprocal(d.Z)};
   constexpr float pad=1.08f;
   float nearest=radius+pad;
   int stack[32]={0};int top=1;
   while(top){
    int id=stack[--top];if(!boxes[id].hit(o,inv,nearest))continue;
    auto node=nodes[id];
    if(node.left>=0){stack[top++]=node.left;stack[top++]=node.right;continue;}
    for(int k=node.begin;k<node.end;k++){
     auto f=dent[k];V a=v[f.a],u=v[f.b]-a,w=v[f.c]-a,h=d.cross(w);
     float det=dot(u,h);if(fabsf(det)<1e-8f)continue;
     V s=o-a;float b=dot(s,h)/det;if(b<0||b>1)continue;
     V q=s.cross(u);float c=dot(d,q)/det;if(c<0||b+c>1)continue;
     float t=dot(w,q)/det;if(t>0&&t<nearest)nearest=t;
    }
   }
   return std::min(.6f*radius,radius+pad-nearest);
  };
  for(int i=0;i<n;i++)offset[i]=travel(origin[i],rays[i]);
  edge.reserve(sides.size());
  for(auto [i,j]:sides){
   float d=travel((origin[i]+origin[j])*.5f,(rays[i]+rays[j])*.5f);
   offset[i]=std::max(offset[i],d);offset[j]=std::max(offset[j],d);
   edge.push_back(.30f*length(v[ids[i]]-v[ids[j]]));
  }
  for(int step=0;step<12;step++){
   std::vector<float> next=offset;int k=0;
   for(auto [i,j]:sides){
    next[i]=std::max(next[i],offset[j]-edge[k]);next[j]=std::max(next[j],offset[i]-edge[k]);++k;
   }
   offset.swap(next);
  }
  for(int i=0;i<n;i++)if(len[i]>10)v[ids[i]]-=rays[i]*(ramp((len[i]-10)/9)*offset[i]/len[i]);
 }
};
