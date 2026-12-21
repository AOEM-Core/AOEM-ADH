#pragma once
#include "Core.h"
#include "Oral.h"
#include <QtCore>
#include <atomic>
#include <mutex>
#include <memory>
struct Shape:QMap<int,V>{
 float cornerSlope=0;
 void clear(){QMap<int,V>::clear();cornerSlope=0;}
};
inline float dot3(V a,V b){return a.X*b.X+a.Y*b.Y+a.Z*b.Z;}
inline V orient(V d,const Pose& a,const Camera& cam){
 V v=Spin(a[156]*60,a[157]*38)(d,{});
 float r=radians(a[158]*30),c=cosf(r),s=sinf(r);
 return Spin(cam.yaw,cam.pitch)({c*v.X-s*v.Y,s*v.X+c*v.Y,v.Z},{});
}
inline V inverseView(V v,const Pose& a,const Camera& cam){
 return {dot3(v,orient({1,0,0},a,cam)),dot3(v,orient({0,1,0},a,cam)),dot3(v,orient({0,0,1},a,cam))};
}
struct Vertex{V p,n;float x,cut,wire,alpha;};
#include "Socket.h"
#include "LidResponse.h"
struct EditorRig: Rig {
 std::array<SocketChart,2> sockets;
 std::array<std::vector<int>,2> globesBySide;
 LidResponse response;
 bool socketReady=false;
 QStringList channels,keys;bool general=false;
 std::vector<std::vector<int>> edges;
 QByteArray regions,zones;
 OralSurface oral;
 mutable std::vector<V> oralInput,oralOutput;
 QMap<QString,QJsonObject> anchors;
 QVector<int> mirror;
 QJsonArray graph;
 // GUI overlays and the render thread can request identical geometry.
 // Keep only an immutable copy of the last local input and its correction.
 struct ContactFrame{std::vector<V> raw,change;float blink=0;};
 mutable std::atomic<std::shared_ptr<const ContactFrame>> cached;
 mutable std::mutex contactMutex;
 mutable std::array<std::shared_ptr<const ContactFrame>,24> recent{};
 mutable unsigned slot=0;
 void openRims(std::vector<V>& v,float strength,const std::array<V,3>& centers)const;
 void closeLids(std::vector<V>& v,float strength,const std::array<V,3>& centers)const;
 void protect(std::vector<V>& v)const;
 // Fit a sphere to the posterior portion of the identity mesh. Use a
 // centroid-relative cap so translating the globe translates the pivot.
 struct Globes{std::array<V,3> pivots{};std::vector<V> points;};
 Globes globes(const Pose& a,const Shape& edits)const{
  Globes out;out.points.resize(N);
  std::array<V,3> mean{};int count[3]{};
  for(int i:ocular){
   V p=base[i];
   for(int j=0;j<K;j++)if(j<12||j>=152){
    float w=a[j<152?j:j+7];if(w)p+=delta[j*N+i]*w;
   }
   p+=edits.value(i);out.points[i]=p;
   mean[eye[i]]+=p;count[eye[i]]++;
  }
  for(int e:{1,2}){
   V origin=mean[e]*(1.f/std::max(1,count[e]));
   out.pivots[e]=joint[e+1]+V((e==1?7:-7)*a[165],7*a[166],a[4]*4);
   double m[4][5]{};
   for(int i:ocular)if(eye[i]==e){
    V q=out.points[i]-origin;
    if(q.Z>3)continue;
    double b[]={2*q.X,2*q.Y,2*q.Z,1.,dot3(q,q)};
    for(int row=0;row<4;row++)for(int col=0;col<5;col++)m[row][col]+=b[row]*b[col];
   }
   bool ok=true;
   for(int k=0;k<4;k++){
    int best=k;
    for(int i=k+1;i<4;i++)if(std::abs(m[i][k])>std::abs(m[best][k]))best=i;
    if(std::abs(m[best][k])<1e-8){ok=false;break;}
    if(best!=k)std::swap(m[k],m[best]);
    double d=m[k][k];for(double& v:m[k])v/=d;
    for(int i=0;i<4;i++)if(i!=k){
     double w=m[i][k];for(int j=k;j<=4;j++)m[i][j]-=w*m[k][j];
    }
   }
   if(ok)out.pivots[e]=origin+V(float(m[0][4]),float(m[1][4]),float(m[2][4]));
  }
  Spin gaze[]={Spin(0,0),Spin(a[152]*30,-a[153]*22),Spin(a[154]*30,-a[155]*22)};
  for(int i:ocular){
   int e=eye[i];
   if(a[150+2*e]!=0||a[151+2*e]!=0)out.points[i]=gaze[e](out.points[i],out.pivots[e]);
  }
  return out;
 }
 std::vector<int> ocular;
 std::vector<V> surface(const Pose& a,const Shape& offsets,const Camera& cam={},std::vector<V>* joints=nullptr,bool guard=false)const{
  auto v=eval(a,cam,joints);
  for(auto i=offsets.begin();i!=offsets.end();++i)v[i.key()]+=orient(i.value(),a,cam);
  auto eyes=globes(a,offsets);
  auto transform=[&](V p){return orient(p-joint[1],a,cam)+Spin(cam.yaw,cam.pitch)(joint[1],{0,0,-100});};
  bool localView=!a[156]&&!a[157]&&!a[158]&&!cam.yaw&&!cam.pitch;
  for(int i:ocular)v[i]=localView?eyes.points[i]:transform(eyes.points[i]);
  if(joints)for(int e:{1,2})(*joints)[e]=transform(eyes.pivots[e]);
  std::shared_ptr<const ContactFrame> corrected;
  if(guard&&regions.size()==N){
   Pose local=a;local[156]=local[157]=local[158]=0;
   auto raw=eval(local);
   for(auto i=offsets.begin();i!=offsets.end();++i)raw[i.key()]+=i.value();
   for(int i:ocular)raw[i]=eyes.points[i];
   auto hit=cached.load();
   float blink=general?0.f:std::clamp(a[12]+a[22],0.f,1.f);
   if(!hit||hit->blink!=blink||std::memcmp(raw.data(),hit->raw.data(),N*sizeof(V))!=0){
    // The UI and render threads may miss the same correction concurrently.
    std::lock_guard guardLock(contactMutex);
    hit=cached.load();
    for(const auto& entry:recent)if(entry&&entry->blink==blink&&
       std::memcmp(raw.data(),entry->raw.data(),N*sizeof(V))==0){
      hit=entry;cached.store(hit);break;
    }
    if(!hit||hit->blink!=blink||std::memcmp(raw.data(),hit->raw.data(),N*sizeof(V))!=0){
    auto frame=std::make_shared<ContactFrame>();frame->raw=raw;frame->change=std::move(raw);
    protect(frame->change);
    frame->blink=blink;
    if(!general&&blink<1)openRims(frame->change,blink,eyes.pivots);
    if(blink>0)closeLids(frame->change,blink,eyes.pivots);
    if(socketReady)for(int side=0;side<2;side++)
     sockets[side].apply(frame->change,eyes.pivots[side+1],globesBySide[side],blink);
    for(int i=0;i<N;i++)frame->change[i]-=frame->raw[i];
    hit=frame;recent[slot++%recent.size()]=frame;cached.store(hit);
    }
   }
   corrected=hit;
   for(int i=0;i<N;i++)v[i]+=orient(hit->change[i],a,cam);
   if(socketReady)response.apply(v,a,cam,blink);
  }
  if(offsets.cornerSlope!=0&&regions.size()==N){
   // Transport the fitted corner gradient in local space. The unguarded
   // shape is additive. Guarded motion attenuates it as the lip rim travels.
   Pose neutral=a;
   std::fill(neutral.begin()+12,neutral.begin()+159,0.f);
   auto rest=eval(neutral);
   for(auto i=offsets.begin();i!=offsets.end();++i)rest[i.key()]+=i.value();
   auto ramp=[](float t){t=std::clamp(t,0.f,1.f);return t*t*(3-2*t);};
   float travel2=0;
   if(corrected)for(int i=0;i<N;i++)if(regions[i]&24){
    V d=corrected->raw[i]-rest[i];
    travel2=std::max(travel2,dot3(d,d));
   }
   float gain=offsets.cornerSlope*(1-ramp((sqrtf(travel2)-1.f)/7.f));
   if(gain!=0)for(int i=0;i<N;i++)if(regions[i]&1){
    V p=corrected?corrected->raw[i]+corrected->change[i]:rest[i];
    float x=fabsf(p.X);
    if(x<=10||x>=54||p.Y>=-67||p.Y<=-139||p.Z<=-9)continue;
    float dy=gain*std::min(x-10,15.f)*ramp((54-x)/18)*ramp((p.Y+139)/22)*ramp((-p.Y-67)/19)*ramp((p.Z+9)/17);
    v[i]+=orient({0,dy,0},a,cam);
   }
  }
  return v;
 }
 static QByteArray file(QString name){QFile f(name);if(!f.open(QIODevice::ReadOnly))return {};return f.readAll();}
 bool load(QString dir){
  recent.fill(nullptr);slot=0;cached.store(nullptr);oralInput.clear();oralOutput.clear();
  auto data=file(dir+"/YA14.bin");auto digest=QCryptographicHash::hash(data,QCryptographicHash::Sha256).toHex();general=digest==publicHash;if((!general&&digest!=hash)||!Rig::read(data.constData(),data.size()))return false;
  for(int i=0;i<M*4;i+=4){for(int j:{0,1,2,0,2,3})tris.push_back(quint32(quads[i+j]));for(int j:{0,1,2,3}){lines.push_back(quint32(quads[i+j]));lines.push_back(quint32(quads[i+(j+1)%4]));}}
  ocular.clear();for(int i=0;i<N;i++)if(eye[i])ocular.push_back(i);
  auto map=file(dir+"/regions.bin");if(map.size()==N+32&&map.left(32).toHex()==digest)regions=map.mid(32);
  socketReady=false;
  auto chartBytes=file(dir+"/socket.json");
  if(!chartBytes.isEmpty()){
   auto record=QJsonDocument::fromJson(chartBytes).object();
   auto charts=record["chart"].toArray();QSet<int> used;
   if(record["base"].toString()!=QString::fromLatin1(digest)||charts.size()!=2||regions.size()!=N)return false;
   for(int s=0;s<2;s++){
    if(!sockets[s].read(charts[s].toArray(),used))return false;
    globesBySide[s].clear();
    for(int i:ocular)if(eye[i]==s+1)globesBySide[s].push_back(i);
    if(globesBySide[s].empty())return false;
   }
   for(int i:used)if(eye[i])return false;
   QSet<int> reserved;
   for(int id:ocular)reserved.insert(id);
   for(auto& chart:sockets){
    for(auto& row:chart.rows)for(int id:row)reserved.insert(id);
    for(int i:{0,1})for(int id:chart.rim[i])reserved.insert(id);
   }
   if(!response.read(file(dir+"/lid_response.json"),digest,regions,reserved))return false;
   socketReady=true;
  }
  auto tongue=file(dir+"/tongue.bin");
  if(tongue.size()==N+32&&tongue.left(32).toHex()==digest)oral.init(*this,regions,tongue.mid(32));
  else oral=OralSurface{};
  auto registry=QJsonDocument::fromJson(file(dir+"/registry.json")).object();
  if(registry["base"].toString()==QString::fromLatin1(digest)){
   for(auto row:registry["points"].toArray()){
    auto point=row.toObject();int t=point["triangle"].toInt(-1);
    if(t>=0&&t<int(tris.size()/3)&&point["bary"].toArray().size()==3)anchors.insert(point["id"].toString(),point);
   }
   for(auto i:registry["zones"].toArray())zones.append(char(i.toInt()));
   for(auto i:registry["mirror"].toArray())mirror<<i.toInt(-1);
   graph=registry["graph"].toArray();
  }
  edges.resize(N);for(size_t i=0;i<lines.size();i+=2){int x=lines[i],y=lines[i+1];edges[x].push_back(y);edges[y].push_back(x);}
  channels=QString::fromUtf8(file(dir+"/channels.txt")).trimmed().split('\n');keys=QString::fromUtf8(file(dir+"/keys.txt")).trimmed().split('\n');
  return channels.size()==68&&keys.size()==49;
 }
};
inline Pose motion(Pose p){
 std::fill(p.begin(),p.begin()+12,0.f);
 std::fill(p.begin()+159,p.end(),0.f);
 return p;
}
struct Doc{
 QJsonObject custom;
 QSet<QString> pins;
 bool guard=false;
 Shape detail;
 float mix=1;
 Shape combined()const{
  auto result=offsets;
  if(mix>0)for(auto i=detail.begin();i!=detail.end();++i)result[i.key()]+=i.value()*mix;
  return result;
 }
 Shape offsets;QSet<int> locks;bool general=false;Pose a{};QMap<int,Pose> frames;};
inline QByteArray serialize(const Doc& d){
 auto pack=[](const Pose& a){QJsonArray x;for(float v:a)x.append(double(v));return x;};
 QJsonObject k;for(auto i=d.frames.begin();i!=d.frames.end();++i)k[QString::number(i.key())]=pack(i.value());
 QJsonArray offsets,locks,detail;
 for(auto i=d.detail.begin();i!=d.detail.end();++i){V v=i.value();detail.append(QJsonArray{i.key(),v.X,v.Y,v.Z});}
 for(auto i=d.offsets.begin();i!=d.offsets.end();++i){V v=i.value();offsets.append(QJsonArray{i.key(),v.X,v.Y,v.Z});}
 for(int i:d.locks)locks.append(i);
 QJsonArray pins;for(auto& id:d.pins)pins.append(id);
 return QJsonDocument(QJsonObject{{"CornerSlope",d.offsets.cornerSlope},{"Custom",d.custom},{"Pins",pins},{"Guard",d.guard},{"Detail",detail},{"Mix",d.mix},{"Offsets",offsets},{"Locks",locks},{"Base",d.general?Rig::publicHash:Rig::hash},{"Pose",pack(d.a)},{"Keys",k}}).toJson(QJsonDocument::Compact);
}
inline bool parse(const QByteArray& bytes,Doc& dest){
 auto obj=QJsonDocument::fromJson(bytes).object();auto hash=obj["Base"].toString();
 bool old=hash=="907702e90137fb6cd2bad83434c1429d31b8eb4d9911b6b7655c085b926aa04d";
 bool previous=hash=="ab2928908bd80a5e98cff8b20701df5ba1bb7effebdaba88fd96e8caf6c30f6b";
 if((!previous&&!old&&hash!=Rig::hash&&hash!=Rig::publicHash)||!obj["Keys"].isObject())return false;
 auto unpack=[&](QJsonArray x,Pose& a){if(x.size()!=(old?110:previous?159:184))return false;for(int i=0;i<x.size();i++){auto t=x.at(i);if(!t.isDouble()||std::abs(t.toDouble())>1.00001)return false;a[old&&i>=103?i+49:i]=float(t.toDouble());}return true;};
 Doc d;
 if(obj.contains("CornerSlope")){
  auto t=obj["CornerSlope"];
  if(!t.isDouble()||std::abs(t.toDouble())>.150001)return false;
  d.offsets.cornerSlope=float(t.toDouble());
 }
 d.general=hash==Rig::publicHash;if(!unpack(obj["Pose"].toArray(),d.a))return false;
 auto k=obj["Keys"].toObject();for(auto it=k.begin();it!=k.end();++it){int n=it.key().toInt();if(n<0||n>420||QString::number(n)!=it.key()||!unpack(it.value().toArray(),d.frames[n]))return false;}
 d.guard=obj["Guard"].toBool();d.mix=float(obj["Mix"].toDouble(1));if(d.mix<0||d.mix>1)return false;
 for(auto key:{"Offsets","Detail"})for(auto x:obj[key].toArray()){
  auto a=x.toArray();int id=a.at(0).toInt(-1);if(a.size()!=4||id<0||id>=Rig::N)return false;
  for(int j=1;j<4;j++)if(!a[j].isDouble()||std::abs(a[j].toDouble())>1000)return false;
  (QString(key)=="Detail"?d.detail:d.offsets)[id]={float(a[1].toDouble()),float(a[2].toDouble()),float(a[3].toDouble())};
 }
 for(auto x:obj["Locks"].toArray()){int i=x.toInt(-1);if(i<0||i>=30)return false;d.locks.insert(i);}
 d.custom=obj["Custom"].toObject();
 for(auto it=d.custom.begin();it!=d.custom.end();++it){
  auto p=it.value().toObject();auto w=p["bary"].toArray();int t=p["triangle"].toInt(-1);
  if(!it.key().startsWith("user.")||it.key()!=p["id"].toString()||w.size()!=3||t<0||t>=Rig::M*2)return false;
  double sum=0;for(auto a:w){if(!a.isDouble()||a.toDouble()<0||a.toDouble()>1)return false;sum+=a.toDouble();}
  if(std::abs(sum-1)>1e-5)return false;
 }
 for(auto s:obj["Pins"].toArray())d.pins.insert(s.toString());
 dest=d;return true;
}
