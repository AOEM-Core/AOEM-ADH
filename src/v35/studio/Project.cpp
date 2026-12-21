#include "Panel.h"
QByteArray Panel::project(){
 auto pack=[](const Entry& e){
  auto c=e.view;
  return QJsonObject{{"doc",QJsonDocument::fromJson(serialize(e.d)).object()},
   {"frame",e.frame},{"action",e.name},{"layout",e.layout},
   {"camera",QJsonArray{c.yaw,c.pitch,c.zoom,c.dx,c.dy}}};
 };
 QJsonArray list;
 for(auto& e:past)list.append(pack(e));
 list.append(pack(snapshot()));
 for(auto it=future.crbegin();it!=future.crend();++it)list.append(pack(*it));
 return QJsonDocument(QJsonObject{{"format","ASRP1"},{"cursor",cursor()},{"states",list}}).toJson(QJsonDocument::Compact);
}
bool Panel::readProject(const QByteArray& bytes){
 auto root=QJsonDocument::fromJson(bytes).object();
 auto states=root["states"].toArray();int at=root["cursor"].toInt(-1);
 if(root["format"]!="ASRP1"||at<0||at>=states.size()||states.size()>97)return false;
 QList<Entry> entries;
 for(auto value:states){
  auto o=value.toObject();Entry e;
  if(!parse(QJsonDocument(o["doc"].toObject()).toJson(),e.d)||e.d.general!=generic())return false;
  e.frame=o["frame"].toInt(-1);e.name=o["action"].toString();e.layout=o["layout"].toString();
  auto a=o["camera"].toArray();
  if(e.frame<0||e.frame>420||a.size()!=5)return false;
  for(auto x:a)if(!x.isDouble()||std::abs(x.toDouble())>1e7)return false;
  auto f=[&](int i){return float(a[i].toDouble());};
  e.view={f(0),f(1),f(2),f(3),f(4)};
  if(e.view.zoom<.4f||e.view.zoom>7)return false;
  if(!e.layout.isEmpty()){
   auto ui=QJsonDocument::fromJson(e.layout.toUtf8()).array();
   if(ui.size()<13||!ui[0].isArray()||!ui[8].isObject())return false;
   for(auto photo:ui[0].toArray()){
    auto u=QUrl(photo.toObject()["url"].toString());
    if(!u.isLocalFile()||!u.host().isEmpty())return false;
   }
  }
  entries<<e;
 }
 auto current=entries.takeAt(at);past=entries.mid(0,at);future=entries.mid(at);
 std::reverse(future.begin(),future.end());
 doc=current.d;fr=current.frame;name=current.name;layout=current.layout;cam=current.view;
 activePoint=-1;compare=false;remember();
 emit restoring(layout);emit historyChanged();sync();return true;
}
bool Panel::backup(){
 if(!rig||activePoint>=0||brushSeed>=0||!fineId.isEmpty())return false;
 if(!QDir(path).mkpath("Characters"))return false;
 if(recoveryFile.isEmpty()){
  recoveryFile=path+"/Characters/Recovery-"+QDateTime::currentDateTime().toString("yyyyMMdd-HHmmss-zzz")+"-"+QString::number(QCoreApplication::applicationPid())+".asrp";
 }
 QSaveFile output(recoveryFile);
 if(!output.open(QIODevice::WriteOnly))return false;
 auto data=project();
 return output.write(data)==data.size()&&output.commit();
}
