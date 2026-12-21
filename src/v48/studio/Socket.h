#pragma once
// Harmonic chart of the posterior socket. The first loop is shared with
// exterior skin. No vertex is added, duplicated or welded during a blink.
struct SocketChart{
 int rows[5][40]{},cap[64]{},rim[3][40]{};
 V circle[40]{},disk[64]{};
 bool read(const QJsonArray& a,QSet<int>& used){
  if(a.size()!=5)return false;
  auto indices=[&](QJsonArray src,auto& dst){
   if(src.size()!=std::size(dst))return false;
   int k=0;for(auto value:src){
    int id=value.toInt(-1);
    if(id<0||id>=Rig::N||used.contains(id))return false;
    dst[k++]=id;used.insert(id);
   }
   return true;
  };
  auto coords=[](QJsonArray src,auto& dst){
   if(src.size()!=std::size(dst))return false;
   int k=0;for(auto value:src){
    auto pair=value.toArray();if(pair.size()!=2)return false;
    V q{float(pair[0].toDouble(9)),float(pair[1].toDouble(9)),0};
    if(dot3(q,q)>1.001f)return false;
    dst[k++]=q;
   }
   return true;
  };
  auto loops=a[0].toArray();if(loops.size()!=5)return false;
  for(int k=0;k<5;k++)if(!indices(loops[k].toArray(),rows[k]))return false;
  auto bands=a[4].toArray();if(bands.size()!=3)return false;
  for(int k=0;k<3;k++){
   auto b=bands[k].toArray();if(b.size()!=40)return false;
   for(int j=0;j<40;j++){
    int id=b[j].toInt(-2);
    if(k==2&&id==-1){rim[k][j]=-1;continue;}
    if(id<0||id>=Rig::N||used.contains(id))return false;
    rim[k][j]=id;used.insert(id);
   }
  }
  return indices(a[1].toArray(),cap)&&coords(a[2].toArray(),circle)&&coords(a[3].toArray(),disk);
 }
 static V direction(V uv,bool back=false){
  float q=dot3(uv,uv);
  return V(2*uv.X,2*uv.Y,back?q-1:1-q)*(1.f/(1+q));
 }
 void apply(std::vector<V>& v,V center,const std::vector<int>& globe,float blink)const{
  constexpr float t[]={.12f,.32f,.61f,1.f};
  constexpr float floor[]={25.6f,26.f,26.6f,27.f};
  constexpr float padding[]={1.f,1.25f,1.3f,1.6f};
  std::vector<V> points;points.reserve(globe.size());
  for(int i:globe)points.push_back(v[i]-center);
  // Fit opposing margins in a shared chart. Keep separate vertex IDs
  // and a sub-resolution clearance to avoid coplanar collision ambiguity.
  float t0=std::clamp((blink-.60f)/.4f,0.f,1.f);
  float lock=t0*t0*(3-2*t0);
  int sign=circle[0].X>0?1:-1;
  if(lock>0){
   V& corner=v[rim[0][0]];
   corner=corner*(1-lock)+(v[rows[0][0]]+v[rim[1][0]])*(lock*.5f);
  }
  float height[17]{};
  if(lock>0)for(int i=1;i<=15;i++)
   height[i]=(v[rim[1][i]].Y+v[rim[1][40-i]].Y)*.5f;
  if(lock>0)for(int i=1;i<=15;i++){
   int u=sign>0?i:40-i,l=40-u;
   V c=(v[rim[1][u]]+v[rim[1][l]])*.5f;
   float y=c.Y,z=c.Z+.1f;
   if(i>=2&&i<=10)y=.5f*y+.25f*(height[i-1]+height[i+1]);
   float weight=lock;
   for(int j:{u,l}){
    float s=j==u?1.f:-1.f;
    auto move=[&](int id,V end){if(id>=0)v[id]=v[id]*(1-weight)+end*weight;};
    move(rim[0][j],V(c.X,y+s*(.00001f+.65f*(1-lock)),z));
    move(rim[1][j],V(c.X,y+s*(.00001f+.65f*(1-lock)),z+(i==1?.3f:.95f)));
    int id=rim[2][j];
    if(i>1&&id>=0)move(id,V(c.X,y+s*.28f,std::max(v[id].Z,z+1.12f)));
   }
  }
  for(int j=0;j<40;j++){
   V p=v[rows[0][j]]-center;
   V start=V(p.X,p.Y,0)*(1.f/std::max(.001f,sqrtf(dot3(p,p))+p.Z));
   for(int k=0;k<4;k++){
    V u=direction(start*(1-t[k])+circle[j]*(1.35f*t[k]));
    float h=0;for(V x:points)h=std::max(h,dot3(x,u));
    v[rows[k+1][j]]=center+u*std::max(floor[k],h+padding[k]);
   }
  }
  for(int j=0;j<64;j++){
   V q=disk[j];
   q=q*(1.f/(1.35f*powf(std::max(1e-12f,dot3(q,q)),.06f)));
   v[cap[j]]=center+direction(q,true)*28.f;
  }
 }
};
