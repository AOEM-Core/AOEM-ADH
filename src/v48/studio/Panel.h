#pragma once
#include "Rig.h"
#include <QtQuick/QQuickRhiItem>
class Panel: public QObject{
 Q_OBJECT
 Q_PROPERTY(int revision READ rev NOTIFY changed)
 Q_PROPERTY(int frame READ frame NOTIFY changed)
 Q_PROPERTY(QString folder READ folder CONSTANT)
 Q_PROPERTY(bool ready READ ready NOTIFY changed)
 Q_PROPERTY(QStringList channels READ channels NOTIFY changed)
 Q_PROPERTY(QStringList keys READ keys NOTIFY changed)
 Q_PROPERTY(QVariantList stamps READ stamps NOTIFY changed)
 int version=0,fr=0;
 Doc displayed;
 bool showingRef=false;
 bool newShape()const{
  return !version||doc.offsets.cornerSlope!=displayed.offsets.cornerSlope||compare!=showingRef||!doc.offsets.isSharedWith(displayed.offsets)||
   !doc.detail.isSharedWith(displayed.detail)||doc.mix!=displayed.mix||doc.guard!=displayed.guard||
   !std::equal(doc.a.begin(),doc.a.begin()+12,displayed.a.begin())||
   !std::equal(doc.a.begin()+159,doc.a.end(),displayed.a.begin()+159);
 }
 struct Entry{Doc d;int frame;QString name;QString layout;Camera view;};
 int brushSeed=-1,tool=0;
 bool painted=false;
 int hit(float x,float y,float w,float h)const;
 bool localChanged=false;
 Shape refOffsets;
 QMap<int,float> influence(int seed,float radius)const;
 QString fineId;
 QStringList moving;
 QMap<QString,float> strengths;
 QJsonObject anchor(QString id)const;
 V location(const QJsonObject& point,const std::vector<V>& v)const;
 QSet<int> fixedVertices()const;
 Entry beforeDrag;int activePoint=-1;QPointF startPoint;
 QList<Entry> past,future;QString name="Start";Pose reference{};QString path;
public:
 using QObject::QObject;
 std::shared_ptr<EditorRig> rig;
 Doc doc;Camera cam;bool compare=false;
 int rev()const{return version;}int frame()const{return fr;}bool ready()const{return bool(rig);}
 QString folder()const{return QUrl::fromLocalFile(path+"/Characters/").toString();}
 QStringList channels()const{return rig?rig->channels:QStringList{};}
 QStringList keys()const{return rig?rig->keys:QStringList{};}
 QVariantList stamps()const{QVariantList a;for(int f:doc.frames.keys())a<<f;return a;}
 void sync(){
  bool update=newShape();
  if(update){displayed=doc;showingRef=compare;}
  version++;emit changed();if(update)emit identityChanged();
 }
 Pose current()const{return compare?reference:doc.a;}
 Q_INVOKABLE bool open(QUrl directory);
 QString layout;
 Q_INVOKABLE bool branded()const{return QFile::exists(":/asr/AOEM.png");}
 Q_INVOKABLE bool generic()const{return rig&&rig->general;}
 Q_INVOKABLE void capture(QString s){layout=s;}
 Entry snapshot(){emit saving();return {doc,fr,name,layout,cam};}
 Q_INVOKABLE void checkpoint(QString s){if(past.size()>95)past.removeFirst();past<<snapshot();future.clear();name=s;emit historyChanged();}
 Q_INVOKABLE void mark(){checkpoint("Edit");}
 Q_INVOKABLE QStringList history()const{QStringList h;for(auto& x:past)h<<x.name;h<<name;for(auto it=future.crbegin();it!=future.crend();++it)h<<it->name;return h;}
 Q_INVOKABLE int cursor()const{return past.size();}
 Q_INVOKABLE void restore(int i){if(i<0||i>past.size()+future.size())return;while(i<past.size())undo(false);while(i>past.size())undo(true);}
 Q_INVOKABLE QVariantMap imageInfo(QUrl u)const;
 Q_INVOKABLE float elevation()const{return cam.pitch;}
 Q_INVOKABLE float angle()const{return cam.yaw;}

 Q_INVOKABLE void undo(bool redo=false);
 Q_INVOKABLE float get(int i)const{return doc.a.at(i);}
 Q_INVOKABLE void set(int i,float v){if(i>=0&&i<184){doc.a[i]=std::clamp(v,-1.f,1.f);sync();}}
 Q_INVOKABLE void preset(int i,bool transfer){if(i>=0&&i<24){checkpoint("Pose "+QString::number(i));Rig::preset(doc.a,i,transfer);sync();}}
 Q_INVOKABLE void reset(){checkpoint("Reset");doc.custom={};doc.pins.clear();doc.detail.clear();doc.mix=1;doc.offsets.clear();doc.locks.clear();doc.a={};doc.a[183]=generic()?0:1;sync();}
 Shape currentOffsets()const{return compare?refOffsets:doc.combined();}
 Q_INVOKABLE void remember(){reference=doc.a;refOffsets=doc.combined();}
 Q_INVOKABLE bool locked(int i)const{return doc.locks.contains(i);}
 Q_INVOKABLE void pin(int i){if(i<0||i>=30)return;checkpoint("Pin");if(!doc.locks.remove(i))doc.locks.insert(i);sync();}
 Q_INVOKABLE QVariantMap measureContour(QString key)const;
 Q_INVOKABLE QVariantList contour(QString key)const;
 Q_INVOKABLE QString fitCandidate(){return io(QUrl::fromLocalFile(path+"/Characters/candidate.ya14"),0);}
 Q_INVOKABLE bool hasFit()const{return QFile::exists(path+"/Characters/candidate.ya14");}
 Q_INVOKABLE QStringList pointIds(QString group)const;
 Q_INVOKABLE QVariantList projected(QStringList ids,float w,float h)const;
 Q_INVOKABLE QVariantMap describe(QString id)const;
 Q_INVOKABLE bool pinned(QString id)const{return doc.pins.contains(id);}
 Q_INVOKABLE void pinFine(QStringList ids);
 Q_INVOKABLE QString addFine(float x,float y,float w,float h,bool mirror);
 Q_INVOKABLE bool soften(QStringList ids,bool mirror);
 Q_INVOKABLE bool fineDown(QString id,QStringList selection);
 Q_INVOKABLE void fineDrag(float x,float y,float scale,float radius,bool mirror,int axis);
 Q_INVOKABLE bool fineUp(bool cancel);
 Q_INVOKABLE bool hasRegions()const{return rig&&rig->regions.size()==Rig::N;}
 Q_INVOKABLE bool guarded()const{return doc.guard&&hasRegions();}
 Q_INVOKABLE void toggleGuard(){if(hasRegions()){checkpoint("Contact");doc.guard=!doc.guard;sync();}}
 Q_INVOKABLE bool brushDown(int type,float x,float y,float w,float h);
 Q_INVOKABLE void dab(float x,float y,float dx,float dy,float w,float h,float radius);
 Q_INVOKABLE void brushUp(bool cancel);
 Q_INVOKABLE float layerMix()const{return doc.mix;}
 Q_INVOKABLE void blend(float v){doc.mix=qBound(0.f,v,1.f);sync();}
 Q_INVOKABLE void eraseDetail(){checkpoint("Clear detail");doc.detail.clear();doc.mix=1;sync();}
 Q_INVOKABLE void localDrag(int i,float x,float y,float scale,float radius,bool mirror,bool depth);
 Q_INVOKABLE void showRef(bool b){compare=b;sync();}
 Q_INVOKABLE void key(bool erase){checkpoint(erase?"Delete key":"Set key");if(erase)doc.frames.remove(fr);else doc.frames[fr]=motion(doc.a);sync();}
 Q_INVOKABLE void seek(int t);
 QString recoveryFile;
 Q_INVOKABLE bool backup();
 QByteArray project();
 bool readProject(const QByteArray& bytes);
 Q_INVOKABLE QString io(QUrl url,int op);
 Q_INVOKABLE QVariantList cameraState()const{return {cam.yaw,cam.pitch,cam.zoom,cam.dx,cam.dy};}
 Q_INVOKABLE void returnView(QVariantList v){
  if(v.size()!=5)return;
  cam={v[0].toFloat(),v[1].toFloat(),v[2].toFloat(),v[3].toFloat(),v[4].toFloat()};sync();
 }
 Q_INVOKABLE void look(float x,float y,int op);
 Q_INVOKABLE QPointF pan()const{return QPointF(cam.dx,cam.dy);}
 Q_INVOKABLE QVariantList photos() const {
  return QJsonDocument::fromJson(EditorRig::file(path+"/references.json")).array().toVariantList();
 }
 Q_INVOKABLE float zoom()const{return cam.zoom;}
 Q_INVOKABLE float lipSlope()const{return doc.offsets.cornerSlope;}
 Q_INVOKABLE void setLipSlope(float v){if(std::isfinite(v)){doc.offsets.cornerSlope=std::clamp(v,-.15f,.15f);sync();}}
 Q_INVOKABLE QVariantList lipSection(float w,float h)const;
 Q_INVOKABLE QVariantList points(float w,float h,bool joints)const;
 Q_INVOKABLE void pointDown(int i,float w,float h);
 Q_INVOKABLE bool pointUp(float w,float h,bool keyframe,bool cancel);
 Q_INVOKABLE void drag(int index,float x,float y,float scale);
signals:void identityChanged();void changed();void saving();void restoring(QString state);void historyChanged();
};
class Viewport:public QQuickRhiItem{
 Q_OBJECT
 Q_PROPERTY(Panel* model MEMBER panel NOTIFY refresh)
 Q_PROPERTY(bool clayLight MEMBER clayLight NOTIFY refresh)
 Q_PROPERTY(int styleId MEMBER style NOTIFY refresh)
 Q_PROPERTY(int preview MEMBER preset NOTIFY refresh)
 Q_PROPERTY(bool transfer MEMBER transfer NOTIFY refresh)
 Q_PROPERTY(int revision MEMBER revision NOTIFY refresh)
public:
 Panel* panel=nullptr;bool clayLight=true;int style=0,preset=-1,revision=0;bool transfer=false;
 Viewport(){setAlphaBlending(true);connect(this,&Viewport::refresh,this,&Viewport::update);}
 QQuickRhiItemRenderer* createRenderer()override;
signals:void refresh();
};
void registerAsr();
