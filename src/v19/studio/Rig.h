#pragma once
#include "Core.h"
#include <QtCore>
struct Vertex{V p,n;float x,cut,wire,alpha;};
struct EditorRig: Rig {
 QStringList channels,keys;bool general=false;
 static QByteArray file(QString name){QFile f(name);if(!f.open(QIODevice::ReadOnly))return {};return f.readAll();}
 bool load(QString dir){
  auto data=file(dir+"/YA14.bin");auto digest=QCryptographicHash::hash(data,QCryptographicHash::Sha256).toHex();general=digest==publicHash;if((!general&&digest!=hash)||!Rig::read(data.constData(),data.size()))return false;
  for(int i=0;i<M*4;i+=4){for(int j:{0,1,2,0,2,3})tris.push_back(quint32(quads[i+j]));for(int j:{0,1,2,3}){lines.push_back(quint32(quads[i+j]));lines.push_back(quint32(quads[i+(j+1)%4]));}}
  channels=QString::fromUtf8(file(dir+"/channels.txt")).trimmed().split('\n');keys=QString::fromUtf8(file(dir+"/keys.txt")).trimmed().split('\n');
  return channels.size()==68&&keys.size()==49;
 }
};
inline Pose motion(Pose p){
 std::fill(p.begin(),p.begin()+12,0.f);
 std::fill(p.begin()+159,p.end(),0.f);
 return p;
}
struct Doc{bool general=false;Pose a{};QMap<int,Pose> frames;};
inline QByteArray serialize(const Doc& d){
 auto pack=[](const Pose& a){QJsonArray x;for(float v:a)x.append(double(v));return x;};
 QJsonObject k;for(auto i=d.frames.begin();i!=d.frames.end();++i)k[QString::number(i.key())]=pack(i.value());
 return QJsonDocument(QJsonObject{{"Base",d.general?Rig::publicHash:Rig::hash},{"Pose",pack(d.a)},{"Keys",k}}).toJson(QJsonDocument::Compact);
}
inline bool parse(const QByteArray& bytes,Doc& dest){
 auto obj=QJsonDocument::fromJson(bytes).object();auto hash=obj["Base"].toString();
 bool old=hash=="907702e90137fb6cd2bad83434c1429d31b8eb4d9911b6b7655c085b926aa04d";
 bool previous=hash=="ab2928908bd80a5e98cff8b20701df5ba1bb7effebdaba88fd96e8caf6c30f6b";
 if((!previous&&!old&&hash!=Rig::hash&&hash!=Rig::publicHash)||!obj["Keys"].isObject())return false;
 auto unpack=[&](QJsonArray x,Pose& a){if(x.size()!=(old?110:previous?159:184))return false;for(int i=0;i<x.size();i++){auto t=x.at(i);if(!t.isDouble()||std::abs(t.toDouble())>1.00001)return false;a[old&&i>=103?i+49:i]=float(t.toDouble());}return true;};
 Doc d;d.general=hash==Rig::publicHash;if(!unpack(obj["Pose"].toArray(),d.a))return false;
 auto k=obj["Keys"].toObject();for(auto it=k.begin();it!=k.end();++it){int n=it.key().toInt();if(n<0||n>420||QString::number(n)!=it.key()||!unpack(it.value().toArray(),d.frames[n]))return false;}
 dest=d;return true;
}
