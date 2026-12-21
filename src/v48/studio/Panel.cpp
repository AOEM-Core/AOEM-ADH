#include "Panel.h"
#include <QtQml>
#include <QImageReader>
void registerAsr(){qmlRegisterType<Panel>("AOEM.ASR",1,0,"Session");qmlRegisterType<Viewport>("AOEM.ASR",1,0,"HeadView");}
bool Panel::open(QUrl u){
 auto model=std::make_shared<EditorRig>();if(!model->load(u.toLocalFile()))return false;path=u.toLocalFile();rig=model;doc={};doc.general=rig->general;doc.a[183]=generic()?0:1;fr=0;past.clear();future.clear();sync();return true;}
void Panel::undo(bool redo){auto& from=redo?future:past;auto& to=redo?past:future;if(!from.empty()){to<<snapshot();auto state=from.takeLast();doc=state.d;fr=state.frame;name=state.name;cam=state.view;emit restoring(state.layout);emit historyChanged();sync();}}
void Panel::seek(int t){
 fr=qBound(0,t,420);auto& k=doc.frames;if(!k.empty()){auto hi=k.lowerBound(fr);auto id=doc.a;
 if(hi==k.end())doc.a=k.last();else if(hi==k.begin()||hi.key()==fr)doc.a=*hi;
 else{auto lo=std::prev(hi);float s=float(fr-lo.key())/(hi.key()-lo.key());
 for(int j=0;j<184;j++)doc.a[j]=(1-s)*(*lo)[j]+s*(*hi)[j];}std::copy_n(id.begin(),12,doc.a.begin());std::copy(id.begin()+159,id.end(),doc.a.begin()+159);}sync();}
QString Panel::io(QUrl url,int op){
 if(!rig||!url.isLocalFile())return "请使用本地文件";
 QString p=url.toLocalFile();if(op==0&&p.endsWith(".asrp",Qt::CaseInsensitive)){
  if(!readProject(EditorRig::file(p)))return "角色数据或版本不匹配";
  return "已载入  "+QFileInfo(p).fileName();
 }
 if(op==3){
  if(!p.endsWith(".asrp",Qt::CaseInsensitive))p+=".asrp";
  QFile file(p);if(!file.open(QIODevice::WriteOnly|QIODevice::NewOnly))return "请另选未使用的文件名";
  auto bytes=project();if(file.write(bytes)!=bytes.size()||!file.flush())return "写入失败";
  return "已保存  "+QFileInfo(p).fileName();
 }
 if(op==0){Doc d;if(!parse(EditorRig::file(p),d)||d.general!=generic())return "角色数据或版本不匹配";checkpoint("Load");doc=d;fr=0;sync();return "已载入  "+QFileInfo(p).fileName();}
 if(!p.endsWith(op==1?".ya14":".obj",Qt::CaseInsensitive))p+=op==1?".ya14":".obj";
 QFile f(p);if(!f.open(QIODevice::WriteOnly|QIODevice::NewOnly))return "请另选未使用的文件名";
 if(op==1){auto data=serialize(doc);if(f.write(data)!=data.size())return "写入失败";}
 else{QTextStream out(&f);out.setRealNumberPrecision(9);for(auto v:rig->surface(doc.a,doc.combined(),{},nullptr,guarded()))out<<"v "<<v.x()<<" "<<v.y()<<" "<<v.z()<<"\n";
 for(int i=0;i<Rig::M;i++){out<<"f";for(int j=0;j<4;j++)out<<" "<<1+rig->quads[4*i+j];out<<"\n";}out.flush();if(out.status()!=QTextStream::Ok)return "导出失败";}
 if(!f.flush())return "写入失败";return "已保存  "+QFileInfo(p).fileName();}
void Panel::look(float x,float y,int op){
 if(op==0){cam.yaw+=x*.36f;cam.pitch+=y*.36f;}if(op==1){cam.dx+=x;cam.dy-=y;}
 if(op==2)cam.zoom=qBound(.4f,cam.zoom*x,7.f);if(op==3){cam={};cam.yaw=x;cam.pitch=y;}sync();}
QVariantList Panel::points(float w,float h,bool joints)const{
 QVariantList out;if(!rig)return out;std::vector<V> j;auto v=rig->surface(current(),currentOffsets(),cam,&j,guarded());
 float s=qMin(w/340,h/410)*cam.zoom;for(int i=0;i<(joints?3:30);i++){auto x=joints?j[i]:v[rig->marks[i]];out<<QPointF(w*.5+(x.X+cam.dx)*s,h*.5-(x.Y+cam.dy)*s);}return out;}
void Panel::drag(int index,float dx,float dy,float s){
 if(!rig||locked(index)||index<0||index>=30||s<=0)return;
 int id=rig->marks[index];auto a=doc.a;auto x=rig->eval(a,cam)[id];V d[184];
 static const std::vector<int> channels[]={
 {0,2,3,165,166},{0,165,166,182},{0,165,166,182},{0,2,3,165,166},{1,5,166},{1,5,166},
 {7,8,173,174},{7,8,173,174},{6,173,174,175},{6,173,174},{10,11,176},
 {160,161},{159,160,161},{159,160,161},{162,160},{163,164},{163,164},
 {167,168,169},{167,168,169},{170,171,172},{170,171,172},{177,178,179},{177,178,179},
 {178,179,180},{178,179},{178,180},{9,176,181},{9,176,181},{6,173,174,175},{6,173,174,175}};
 float A=.18f,B=0,C=.18f;
 for(int i:channels[index]){a[i]+=.05f;auto r=(rig->eval(a,cam)[id]-x)*20;d[i]=r;a[i]=doc.a[i];A+=r.X*r.X;B+=r.X*r.Y;C+=r.Y*r.Y;}
 for(int i:channels[index])doc.a[i]=qBound(-1.f,a[i]+(d[i].X*(C*dx+B*dy)-d[i].Y*(A*dy+B*dx))/(s*(A*C-B*B)),1.f);sync();}




QVariantMap Panel::imageInfo(QUrl u)const{
 if(!u.isLocalFile())return {};
 QFileInfo f(u.toLocalFile());if(!f.isFile()||f.size()>100*1024*1024)return {};
 QImageReader reader(f.filePath());reader.setAutoTransform(true);auto size=reader.size();
 if(!size.isValid()||size.isEmpty()||qint64(size.width())*size.height()>60000000||!reader.canRead())return {};
 if(reader.transformation()&QImageIOHandler::TransformationRotate90)size.transpose();
 auto test=size.scaled(256,256,Qt::KeepAspectRatio);reader.setScaledSize(test);if(reader.read().isNull())return {};
 return {{"url",u.toString()},{"en",f.fileName()},{"zh",f.fileName()},{"key","+"},{"w",size.width()},{"h",size.height()},{"cx",size.width()*.5},{"cy",size.height()*.47},{"span",qMin(size.width()*.23,size.height()*.2)},{"yaw",0}};
}


void Panel::pointDown(int i,float w,float h){
 if(!rig||i<0||i>=30||compare||locked(i))return;
 localChanged=false;beforeDrag=snapshot();activePoint=i;startPoint=points(w,h,false).at(i).toPointF();
}
bool Panel::pointUp(float w,float h,bool keyframe,bool cancel){
 if(activePoint<0)return false;
 int i=activePoint;activePoint=-1;
 auto delta=points(w,h,false).at(i).toPointF()-startPoint;
 if(cancel||(!localChanged&&QPointF::dotProduct(delta,delta)<.01)){
  doc=beforeDrag.d;sync();return false;
 }
 if(past.size()>95)past.removeFirst();
 past<<beforeDrag;future.clear();
 Q_UNUSED(keyframe);
 name=QString("@%1|%2|%3|%4").arg(i).arg(delta.x(),0,'f',2).arg(-delta.y(),0,'f',2).arg(fr);
 emit historyChanged();sync();return true;
}







QVariantList Panel::contour(QString key)const{
 return measureContour(key).value("rows").toList();
}
QVariantMap Panel::measureContour(QString key)const{
 auto view=QJsonDocument::fromJson(EditorRig::file(path+"/views.json")).object()["views"].toObject()[key].toObject();
 auto c=view["camera"].toArray();if(c.size()!=4||!rig)return {};
 double cx=c[0].toDouble(),cy=c[1].toDouble(),s=c[2].toDouble()/90;
 float angle=float(c[3].toDouble());
 if(fabsf(cam.yaw-angle)>.01f||fabsf(cam.pitch)>.01f)return {};
 struct Row{double y,side,target,best=-1e8;};
 std::vector<Row> rows;
 for(auto line:view["curve"].toArray()){
  auto a=line.toArray();if(a.size()==3)rows.push_back({a[0].toDouble(),a[1].toDouble(),a[2].toDouble()});
 }
 if(rows.empty())return {};
 std::stable_sort(rows.begin(),rows.end(),[](auto a,auto b){return a.y<b.y;});
 auto v=rig->surface(current(),currentOffsets(),cam,nullptr,guarded());
 double shift=100*sin(radians(angle));
 // Each projected edge only visits rows in its half-open height interval.
 for(size_t k=0;k<rig->tris.size();k+=3)for(int j=0;j<3;j++){
  V p=v[rig->tris[k+j]],q=v[rig->tris[k+(j+1)%3]];
  double y=cy-s*p.Y,z=cy-s*q.Y;
  if(y>z){std::swap(p,q);std::swap(y,z);}
  if(y==z||z<=rows.front().y||y>rows.back().y)continue;
  auto it=std::lower_bound(rows.begin(),rows.end(),y,[](const Row& r,double h){return r.y<h;});
  for(;it!=rows.end()&&it->y<z;++it){
   double x=cx+s*(p.X+(it->y-y)*(q.X-p.X)/(z-y)-shift);
   it->best=std::max(it->best,it->side*x);
  }
 }
 using Path=std::vector<QPointF>;
 Path paths[2][2];
 QVariantList horizontal,nearest;
 double rowTotal=0,rowPeak=0,nearTotal=0,nearPeak=0;
 auto add=[](Path& path,QPointF point){
  if(!path.empty()){
   auto a=path.back();
   int n=std::clamp(int(std::ceil(QLineF(a,point).length()*4)),2,4096);
   for(int i=1;i<n;i++)path.push_back(a+(point-a)*(double(i)/n));
  }
  path.push_back(point);
 };
 for(auto& r:rows){
  if(r.best<=-1e8)return {};
  QPointF a(r.target,r.y),b(r.side*r.best,r.y);
  auto& pair=paths[r.side>0];add(pair[0],a);add(pair[1],b);
  horizontal<<a<<b;
  auto err=std::abs(a.x()-b.x());rowTotal+=err;rowPeak=std::max(rowPeak,err);
 }
 for(auto& pair:paths)for(int dir=0;dir<2;dir++){
  auto& dst=pair[1-dir];if(dst.empty())continue;
  for(auto a:pair[dir]){
   auto mid=std::lower_bound(dst.begin(),dst.end(),a.y(),[](QPointF p,double h){return p.y()<h;});
   auto best=dst.front();double score=1e16;
   auto visit=[&](QPointF p){
    QPointF d=p-a;if(d.y()*d.y()>score)return false;
    double dist=QPointF::dotProduct(d,d);
    if(dist<score){score=dist;best=p;}
    return true;
   };
   for(auto i=mid;i!=dst.end()&&visit(*i);++i){}
   for(auto i=mid;i!=dst.begin()&&visit(*--i);){}
   nearest<<a<<best;
   double err=std::sqrt(score);nearTotal+=err;nearPeak=std::max(nearPeak,err);
  }
 }
 return {{"rows",horizontal},{"nearest",nearest},{"rowMean",rowTotal/rows.size()},
  {"rowPeak",rowPeak},{"nearMean",nearTotal*2/nearest.size()},{"nearPeak",nearPeak}};
}


QVariantList Panel::lipSection(float w,float h)const{
 // Measure in object space and project the nearest lip pair into the orbit camera.
 QVariantList out;
 auto pose=current();
 if(!rig||!hasRegions()||fabsf(remainderf(cam.yaw,360.f))>55.f||fabsf(cam.pitch)>30.f||
    fabsf(pose[156])+fabsf(pose[157])+fabsf(pose[158])>.0001f)return out;
 auto v=rig->surface(pose,currentOffsets(),{},nullptr,guarded());
 struct SegmentYZ{
  V a,b;
  float height(float z)const{return a.Y+(b.Y-a.Y)*((z-a.Z)/(b.Z-a.Z));}
 };
 std::array<std::vector<SegmentYZ>,121> upper,lower;
 const auto& t=rig->tris;
 for(size_t k=0;k+2<t.size();k+=3){
  int mask=rig->regions[t[k]]&rig->regions[t[k+1]]&rig->regions[t[k+2]]&24;
  if(mask!=8&&mask!=16)continue;
  auto& bank=mask==8?upper:lower;
  V p[]={v[t[k]],v[t[k+1]],v[t[k+2]]};
  int start=std::max(0,int(ceilf(2*std::min({p[0].X,p[1].X,p[2].X})))+60);
  for(int j=start;j<=120&&j<2*std::max({p[0].X,p[1].X,p[2].X})+60;j++){
   V q[2];int count=0;float x=j*.5f-30;
   for(int n=0;n<3;n++){
    V a=p[n],b=p[(n+1)%3];
    if((a.X<=x)!=(b.X<=x))q[count++]=a+(b-a)*((x-a.X)/(b.X-a.X));
   }
   if(count!=2||fabsf(q[1].Z-q[0].Z)<1.e-6f)continue;
   if(q[1].Z<q[0].Z)std::swap(q[0],q[1]);
   bank[j].push_back({q[0],q[1]});
  }
 }
 float s=qMin(w/340,h/410)*cam.zoom;
 for(int j=0;j<=120;j++){
  float best=1.e9f,mid=0,depth=0;
  for(const auto& u:upper[j])for(const auto& l:lower[j]){
   float lo=std::max(u.a.Z,l.a.Z),hi=std::min(u.b.Z,l.b.Z);
   if(lo>hi)continue;
   for(float z:{lo,hi}){
    float a=u.height(z),b=l.height(z);
    if(a-b<best){depth=z;best=a-b;mid=(a+b)*.5f;}
   }
  }
  auto point=Spin(cam.yaw,cam.pitch)({j*.5f-30,mid,depth},{0,0,-100});
  out<<QVariantMap{{"x",w*.5+(point.X+cam.dx)*s},{"y",h*.5-(point.Y+cam.dy)*s},
                   {"station",j*.5-30},{"depth",depth},{"height",mid},
                   {"valid",best<1.e8f},{"gap",best}};
 }
 return out;
}
