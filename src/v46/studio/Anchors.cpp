#include "Panel.h"
namespace {
V unit(V d){return d*(1.f/sqrtf(std::max(1e-14f,dot3(d,d))));}
QVariantList vec(V p){return {p.X,p.Y,p.Z};}
}
QJsonObject Panel::anchor(QString id)const{
 if(!rig)return {};
 return id.startsWith("user.")?doc.custom.value(id).toObject():rig->anchors.value(id);
}
V Panel::location(const QJsonObject& p,const std::vector<V>& v)const{
 V a{};int t=p["triangle"].toInt(-1);if(t<0||t>=2*Rig::M)return a;
 auto w=p["bary"].toArray();
 for(int j=0;j<3;j++)a+=v[rig->tris[t*3+j]]*float(w[j].toDouble());
 return a;
}
QStringList Panel::pointIds(QString group)const{
 QStringList ids;if(!rig)return ids;
 if(group.startsWith("line")){
  static const QList<QList<int>> paths={{186,185,184,183,170,171,172,173,174,175},{186,182,181,180,179,178,177,201,176,175},{197,196,195,194,193,192,191,190},{128,129,130,131,132,133,134,135},{137,138,139,140,141,142,136,135},{226,227,228,229,230,231,232},{233,234,235,236,237,238,239},{69,70,71,72,117},{96,95,94,98,97,87,57,58},{204,205,206,207,208,209,210,211,212}};
  int i=group.mid(4).toInt();
  if(i<0||i>=paths.size()*2)return {};
  for(int k:paths[i/2]){
   QString id="glr."+QString::number(k);
   if(i%2)id=anchor(id)["mirror"].toString();
   if(anchor(id)["editable"].toBool())ids<<id;
  }
  return ids;
 }
 if(group=="user")return doc.custom.keys();
 for(auto it=rig->anchors.begin();it!=rig->anchors.end();++it){
  auto& p=it.value();auto g=p["group"].toString();
  if(g==group||(group=="all"&&p["source"]=="GLR-v4"))ids<<it.key();
 }
 return ids;
}
QVariantList Panel::projected(QStringList ids,float w,float h)const{
 QVariantList out;if(!rig||ids.empty())return out;
 auto v=rig->surface(current(),currentOffsets(),cam,nullptr,guarded());
 float s=qMin(w/340,h/410)*cam.zoom;
 for(auto& id:ids){
  auto p=anchor(id);V d=location(p,v);
  out<<QPointF(w*.5f+s*(d.X+cam.dx),h*.5f-s*(d.Y+cam.dy));
 }
 return out;
}
QVariantMap Panel::describe(QString id)const{
 auto p=anchor(id);if(p.isEmpty())return {};
 auto state=p.toVariantMap();auto pose=doc.a;
 std::fill(pose.begin()+12,pose.begin()+159,0.f);
 auto v=rig->surface(current(),currentOffsets(),{},nullptr,guarded());
 int t=p["triangle"].toInt()*3;
 V a=v[rig->tris[t]],b=v[rig->tris[t+1]],c=v[rig->tris[t+2]];
 auto u=unit(b-a),n=unit(u.cross(c-a));
 state["neutral"]=vec(location(p,rig->surface(pose,doc.combined())));
 state["position"]=vec(location(p,v));state["normal"]=vec(n);
 state["tangent"]=vec(u);state["bitangent"]=vec(n.cross(u));state["locked"]=pinned(id);
 return state;
}
QSet<int> Panel::fixedVertices()const{
 QSet<int> fixed;
 for(int mark:doc.locks)fixed.insert(rig->marks[mark]);
 for(auto& id:doc.pins){
  auto p=anchor(id);if(p.isEmpty())continue;
  int t=p["triangle"].toInt()*3;auto a=p["bary"].toArray();
  for(int j=0;j<3;j++)if(a[j].toDouble()>1e-7)fixed.insert(rig->tris[t+j]);
 }
 return fixed;
}
void Panel::pinFine(QStringList ids){
 if(ids.empty())return;
 checkpoint("Pin");bool clear=doc.pins.contains(ids.first());
 for(auto& id:ids)if(!anchor(id).isEmpty()){if(clear)doc.pins.remove(id);else doc.pins.insert(id);}
 sync();
}
QString Panel::addFine(float x,float y,float w,float h,bool mirror){
 if(!rig||compare||w<=0||h<=0||rig->regions.size()!=Rig::N)return {};
 float s=qMin(w/340,h/410)*cam.zoom;
 x=(x-w/2)/s-cam.dx;y=(h/2-y)/s-cam.dy;
 auto v=rig->surface(doc.a,doc.combined(),cam,nullptr,guarded());
 float top=-1e9;int t=-1;QJsonArray bary;
 for(int i=0;i<rig->tris.size();i+=3){
  V p=v[rig->tris[i]],a=v[rig->tris[i+1]]-p,b=v[rig->tris[i+2]]-p;
  float det=a.X*b.Y-a.Y*b.X;if(fabsf(det)<1e-8f)continue;
  float u=((x-p.X)*b.Y-(y-p.Y)*b.X)/det,z=(a.X*(y-p.Y)-a.Y*(x-p.X))/det;
  if(u<0||z<0||u+z>1)continue;
  float depth=p.Z+u*a.Z+z*b.Z;if(depth<=top)continue;
  top=depth;t=i/3;bary=QJsonArray{qMax(0.f,1-u-z),u,z};
 }
 if(t<0)return {};
 for(int j=0;j<3;j++)if(!(rig->regions[rig->tris[3*t+j]]&1))return {};
 auto uid=[](){return "user."+QUuid::createUuid().toString(QUuid::WithoutBraces);};
 auto id=uid();
 QJsonObject p{{"id",id},{"source","user"},{"object","head"},{"kind","control"},{"label",id.left(13)},{"radius",9},
  {"falloff","smoothstep"},{"group","user"},{"editable",true},{"triangle",t},{"bary",bary},{"dof",QJsonArray{"screen","depth","normal"}}};
 checkpoint("Add point");
 if(mirror&&rig->mirror.size()==Rig::N){
  // Map weights using the official mirror permutation. A different quad diagonal requires a basis change.
  QMap<int,double> weights;
  for(int j=0;j<3;j++)weights[rig->mirror[rig->tris[t*3+j]]]=bary[j].toDouble();
  for(int k=0;k<Rig::M&&!weights.contains(-1);k++){
   const int* q=rig->quads.data()+4*k;int found=0;
   for(int j=0;j<4;j++)found+=weights.contains(q[j]);
   if(found!=3)continue;
   double u=weights.value(q[1])+weights.value(q[2]),v0=weights.value(q[2])+weights.value(q[3]);
   auto other=uid();auto b=p;b["id"]=other;b["label"]=other.left(13);
   b["triangle"]=2*k+(u<v0);
   b["bary"]=u>=v0?QJsonArray{qMax(0.,1-u),u-v0,v0}:QJsonArray{qMax(0.,1-v0),u,v0-u};
   b["mirror"]=id;p["mirror"]=other;doc.custom.insert(other,b);break;
  }
 }
 doc.custom.insert(id,p);sync();return id;
}
bool Panel::fineDown(QString id,QStringList selection){
 if(!rig||compare||pinned(id)||!anchor(id)["editable"].toBool())return false;
 beforeDrag=snapshot();fineId=id;moving=selection;
 if(!moving.contains(id))moving<<id;
 moving.removeDuplicates();localChanged=false;return true;
}
void Panel::fineDrag(float x,float y,float scale,float radius,bool mirror,int axis){
 if(fineId.isEmpty()||scale<=0||compare)return;
 V delta=inverseView((axis?V{0,0,-y}:V{x,-y,0})*(1.f/scale),doc.a,cam);
 if(axis==2){
  auto p=anchor(fineId);int t=p["triangle"].toInt()*3;
  Pose a=doc.a;a[156]=a[157]=a[158]=0;
  auto v=rig->surface(a,doc.combined());
  auto origin=v[rig->tris[t]];
  delta=unit((v[rig->tris[t+1]]-origin).cross(v[rig->tris[t+2]]-origin))*(-y/scale);
 }
 auto blocked=fixedVertices();
 QMap<int,float> positive,negative;
 auto add=[&](QString id,QMap<int,float>& dst){
  auto p=anchor(id);if(!p["editable"].toBool()||pinned(id))return;
  int t=p["triangle"].toInt()*3;auto a=p["bary"].toArray();
  for(int j=0;j<3;j++)if(a[j].toDouble()>1e-7&&blocked.contains(rig->tris[t+j]))return;
  for(int j=0;j<3;j++)if(a[j].toDouble()>1e-7){
   int seed=rig->tris[t+j];
   auto weights=influence(seed,qBound(2.f,radius>0?radius:float(p["radius"].toDouble(8)),40.f));
   for(auto it=weights.begin();it!=weights.end();++it)dst[it.key()]=std::max(dst.value(it.key()),it.value());
   dst[seed]=1;
  }
 };
 for(auto& id:moving){
  if(pinned(id)||!anchor(id)["editable"].toBool())continue;
  add(id,positive);
  if(mirror)add(anchor(id)["mirror"].toString(),negative);
 }
 QSet<int> ids;for(int k:positive.keys())ids.insert(k);for(int k:negative.keys())ids.insert(k);
 for(int k:ids){
  float a=positive.value(k),b=negative.value(k),w=std::max(a,b);
  V d{delta.X*(a-b),delta.Y*w,delta.Z*w};
  if(dot3(d,d)>1e-12f){doc.offsets[k]+=d;localChanged=true;}
 }
 sync();
}
bool Panel::fineUp(bool cancel){
 if(fineId.isEmpty())return false;
 auto id=fineId;fineId.clear();moving.clear();
 if(cancel||!localChanged){doc=beforeDrag.d;sync();return false;}
 auto p=anchor(id);
 V d=location(p,rig->surface(doc.a,doc.combined()))-location(p,rig->surface(beforeDrag.d.a,beforeDrag.d.combined()));
 if(past.size()>=96)past.removeFirst();past<<beforeDrag;future.clear();
 name=QString("%1  Δ%2,%3,%4").arg(id).arg(d.X,0,'f',2).arg(d.Y,0,'f',2).arg(d.Z,0,'f',2);
 emit historyChanged();sync();return true;
}

bool Panel::soften(QStringList ids,bool mirror){
 if(!rig||compare||!fineId.isEmpty())return false;
 if(mirror){auto copy=ids;for(auto id:copy)ids<<anchor(id)["mirror"].toString();}
 QSet<int> patch;
 for(auto id:ids){
  auto p=anchor(id);if(!p["editable"].toBool()||pinned(id))continue;
  int t=3*p["triangle"].toInt();
  for(int k=0;k<3;k++)if(p["bary"].toArray().at(k).toDouble()>0)
   for(int i:influence(rig->tris[t+k],10).keys())if(doc.offsets.contains(i))patch.insert(i);
 }
 if(patch.empty())return false;
 auto src=doc.offsets;QMap<int,V> changes,normals;
 // Filter displacement only and preserve the first variation of signed volume.
 auto pose=doc.a;pose[156]=pose[157]=pose[158]=0;
 auto v=rig->surface(pose,doc.combined());
 for(int t=0;t<6*Rig::M;t+=3){
  auto p=rig->tris.data()+t;V n=(v[p[1]]-v[p[0]]).cross(v[p[2]]-v[p[0]]);
  for(int j=0;j<3;j++)if(patch.contains(p[j]))normals[p[j]]+=n;
 }
 double flux=0,denom=0;
 for(int i:patch){
  V mean{};int count=0;
  for(int j:rig->edges[i]){
   if(!patch.contains(j))continue;
   if(rig->zones.size()==Rig::N&&rig->zones[i]!=rig->zones[j])continue;
   if(rig->regions.size()==Rig::N&&((rig->regions[i]^rig->regions[j])&24))continue;
   mean+=src.value(j);count++;
  }
  if(count<2)continue;
  auto d=(mean*(1.f/count)-src.value(i))*.42f;changes[i]=d;
  flux+=dot3(d,normals[i]);denom+=dot3(normals[i],normals[i]);
 }
 if(denom<1e-9)return false;
 checkpoint("Smooth "+ids.first());
 for(int i:changes.keys())doc.offsets[i]+=changes[i]-normals[i]*float(flux/denom);
 sync();return true;
}
