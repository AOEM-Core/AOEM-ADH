#pragma once
// Local strip displacements in rig units. Evaluate after the contact cache
// so alternating gaze, pose and camera order cannot reuse a stale response.
struct LidResponse {
 struct Weight{int id,strip;float weight;};
 using Modes=std::array<V,3>;
 using Segment=std::array<Modes,4>;
 std::vector<std::array<Segment,20>> curves;
 std::vector<Weight> weights;
 bool read(QByteArray bytes,const QByteArray& digest,const QByteArray& regions,const QSet<int>& reserved){
  curves.clear();weights.clear();
  if(bytes.isEmpty())return true;
  auto doc=QJsonDocument::fromJson(bytes).object();
  if(doc["version"].toInt()!=1||doc["base"].toString()!=QString::fromLatin1(digest))return false;
  auto all=doc["segments"].toArray();
  if(all.size()!=24)return false;
  curves.resize(24);
  for(int i=0;i<24;i++){
   auto segments=all[i].toArray();if(segments.size()!=20)return false;
   for(int j=0;j<20;j++){
    auto terms=segments[j].toArray();if(terms.size()!=4)return false;
    for(int k=0;k<4;k++){
     auto modes=terms[k].toArray();if(modes.size()!=3)return false;
     for(int m=0;m<3;m++){
      auto pair=modes[m].toArray();if(pair.size()!=2)return false;
      double y=pair[0].toDouble(1e9),z=pair[1].toDouble(1e9);
      if(std::abs(y)>1e6||std::abs(z)>1e6)return false;
      curves[i][j][k][m]=V(0,float(y),float(z));
     }
    }
   }
  }
  QSet<int> seen;
  for(auto row:doc["weights"].toArray()){
   auto a=row.toArray();if(a.size()!=3)return false;
   int id=a[0].toInt(-1),s=a[1].toInt(-1);float w=a[2].toDouble(-1);
   if(id<0||id>=regions.size()||!(regions[id]&1)||reserved.contains(id)||seen.contains(id)
     ||s<0||s>=24||!(w>0&&w<=1))return false;
   seen.insert(id);weights.push_back({id,s,w});
  }
  return !weights.empty();
 }
 void apply(std::vector<V>& v,const Pose& a,const Camera& cam,float blink)const{
  if(curves.empty()||blink<=0)return;
  const int j=std::min(19,int(blink*20));
  float t=blink-j*.05f;
  float alt=std::clamp(a[22]/blink,0.f,1.f);
  std::array<V,24> offset{};
  for(int i=0;i<24;i++){
   float down=std::clamp(-a[i<12?153:155]/.65f,0.f,1.f);
   Modes m{};
   for(auto& term:curves[i][j])for(int k=0;k<3;k++)m[k]=m[k]*t+term[k];
   auto delta=(m[0]*(1-down)+m[2]*down)*(1-alt)+m[1]*alt;
   if(dot3(delta,delta)>64)return;
   offset[i]=orient(delta,a,cam);
  }
  for(auto w:weights)v[w.id]+=offset[w.strip]*w.weight;
 }
};
