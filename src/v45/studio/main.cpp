#include "Panel.h"
#include <QQmlApplicationEngine>
#include <QQmlContext>
#include <QQuickWindow>
#include <QGuiApplication>
#include <QIcon>
#include <QImage>

static QFile logFile;
int main(int argc,char** argv){
 QGuiApplication app(argc,argv);
 app.setApplicationName("ASR Studio");app.setOrganizationName("AOEM");
 auto dir=app.applicationDirPath();app.setWindowIcon(QIcon(dir+"/AOEM.ico"));
 auto args=app.arguments();
 if(args.contains("--contacts")){
  EditorRig model;if(!model.load(dir)||model.regions.size()!=Rig::N)return 2;
  Doc input;
  if(args.contains("--candidate")){
   if(!parse(EditorRig::file(dir+"/Characters/candidate.ya14"),input)||input.general!=model.general)return 5;
  }else input.a[183]=model.general?0:1;
  auto edits=input.combined();
  QFile f(dir+"/contacts.raw");if(!f.open(QIODevice::WriteOnly|QIODevice::Truncate))return 3;
  for(int j=0;j<26;j++){
   Pose a=input.a;Rig::preset(a,j<24?j:j==24?1:13,false);
   if(j==24)a[153]=a[155]=-.65f;
   if(j==25)a[27]=.5f;
   auto raw=model.surface(a,edits),clean=model.surface(a,edits,{},nullptr,true);
   for(auto& v:{raw,clean})if(f.write((char*)v.data(),Rig::N*12)!=Rig::N*12)return 4;
  }
  if(args.contains("--dense-blink")){
   QFile dense(dir+"/dense.raw");if(!dense.open(QIODevice::WriteOnly|QIODevice::Truncate))return 38;
   for(int mode=0;mode<3;mode++)for(int k=0;k<=100;k++){
    auto a=input.a;Rig::preset(a,0,false);
    a[mode==1?22:12]=k/100.f;
    if(mode==2)a[153]=a[155]=-.65f;
    auto clean=model.surface(a,edits,{},nullptr,true);
    if(dense.write((char*)clean.data(),Rig::N*12)!=Rig::N*12)return 39;
   }
  }
  if(args.contains("--sweep")){
   QFile sweep(dir+"/sweep.raw");if(!sweep.open(QIODevice::WriteOnly|QIODevice::Truncate))return 6;
   for(int k=0;k<24;k++){
    Pose p=input.a,q=input.a;Rig::preset(p,k,false);Rig::preset(q,(k+1)%24,false);
    for(int j=0;j<=10;j++){
     auto a=p;for(int c=0;c<a.size();c++)a[c]+=(q[c]-p[c])*(j*.1f);
     auto clean=model.surface(a,edits,{},nullptr,true);
     if(sweep.write((char*)clean.data(),Rig::N*12)!=Rig::N*12)return 7;
    }
   }
  }
  return 0;
 }
 bool test=args.contains("--test"),embed=args.contains("--embed");
 if(test){logFile.setFileName(dir+(args.contains("--bench")?"/bench.log":embed?"/embed.log":"/check.log"));logFile.open(QFile::WriteOnly|QFile::Truncate);qInstallMessageHandler([](QtMsgType,const QMessageLogContext&,const QString& text){logFile.write(text.toUtf8()+"\n");logFile.flush();});}
 QQuickWindow::setGraphicsApi(QSGRendererInterface::Vulkan);
 registerAsr();QQmlApplicationEngine engine;
 auto ctx=engine.rootContext();ctx->setContextProperty("assetRoot",QUrl::fromLocalFile(dir+"/"));ctx->setContextProperty("testing",test);
 engine.load(QUrl(embed?"qrc:/shell/Embed.qml":"qrc:/shell/Main.qml"));if(engine.rootObjects().isEmpty())return 2;
 auto window=qobject_cast<QQuickWindow*>(engine.rootObjects().first());if(!window)return 3;
 bool bench=args.contains("--bench");
 if(!bench&&(args.contains("--review")||args.contains("--candidate"))){
  auto panel=window->findChild<Panel*>();auto root=window->findChild<QQuickItem*>("asrEditor");
  if(!panel||!root||!panel->hasFit())return 14;
  panel->fitCandidate();if(panel->doc.offsets.empty())return 15;
  if(args.contains("--protect")&&!panel->guarded())panel->toggleGuard();
  root->setProperty("overlay",false);root->setProperty("handles",false);
  bool lips=args.contains("--lip-edit")||args.contains("--lips");
  bool edit=args.contains("--nose-edit")||args.contains("--lip-edit");
  if(args.contains("--guide-review")||edit){
   bool nose=args.contains("--nose")||args.contains("--nose-edit");
   auto list=root->property("pictures").value<QJSValue>().toVariant().toList();
   int idx=-1;
   for(int i=0;i<list.size();i++)if(!list[i].toMap()["guides"].toList().isEmpty()&&(!(nose||lips)||list[i].toMap()["key"].toString()=="03_04")){idx=i;break;}
   if(idx<0)return 28;
   QMetaObject::invokeMethod(root,"choosePhoto",Q_ARG(QVariant,QVariant(idx)),Q_ARG(QVariant,QVariant(false)));
   root->setProperty("opacityRef",0.0);
   if(lips){panel->look(0,-95,1);panel->look(5.2f,0,2);}
   else if(nose){panel->look(0,-54,1);panel->look(5.2f,0,2);}
   if(lips&&!edit){
    auto sample=panel->lipSection(1240,900);
    if(sample.size()!=121)return 31;
    auto slope=panel->lipSlope();
    panel->checkpoint("Test corner");
    panel->setLipSlope(slope>0?-.15f:.15f);
    Doc check;
    if(!parse(serialize(panel->doc),check)||check.offsets.cornerSlope!=panel->lipSlope()||panel->lipSection(1240,900)==sample)return 36;
    panel->undo(false);
    if(panel->lipSlope()!=slope||panel->lipSection(1240,900)!=sample)return 37;
    auto original=panel->cam;
    for(int yaw:{-32,32}){
     panel->cam.yaw=yaw;
     auto tilted=panel->lipSection(1240,900);
     if(tilted.size()!=sample.size())return 34;
     for(int k=0;k<sample.size();k++){
      auto a=sample[k].toMap(),b=tilted[k].toMap();
      if(a["gap"]!=b["gap"]||a["height"]!=b["height"])return 35;
     }
    }
    panel->cam=original;
    auto saved=panel->doc.a;
    Rig::preset(panel->doc.a,13,false);
    auto posed=panel->lipSection(1240,900);
    panel->doc.a=saved;
    if(posed==sample||sample!=panel->lipSection(1240,900))return 32;
    QFile file(dir+"/sections.json");
    if(!file.open(QIODevice::WriteOnly))return 33;
    file.write(QJsonDocument(QJsonArray::fromVariantList(sample)).toJson());
   }
   if(edit)root->setProperty("traceMode",1);
   else
   for(int j=1;j<=4;++j)QTimer::singleShot(700*j,window,[=]{
    for(auto type:{QEvent::KeyPress,QEvent::KeyRelease}){
     QKeyEvent event(type,Qt::Key_G,Qt::NoModifier,"g");QCoreApplication::sendEvent(window,&event);
    }
    QTimer::singleShot(350,window,[=]{
     auto layer=window->findChild<QQuickItem*>("drawingGuides");
     if(!layer||layer->isVisible()!=(j!=4)||root->property("traceMode").toInt()!=j%4||!window->grabWindow().save(dir+QString("/guides%1.png").arg(j)))QCoreApplication::exit(29);
     else if(j==4)QCoreApplication::quit();
    });
   });
   if(!edit)QTimer::singleShot(8000,window,[]{QCoreApplication::exit(30);});
  }
  if(args.contains("--heat-review")){
   window->resize(1540,1040);
   auto list=root->property("pictures").value<QJSValue>().toVariant().toList();
   int idx=-1;
   for(int i=0;i<list.size();i++)if(list[i].toMap()["key"].toString()=="07_05")idx=i;
   if(idx<0)return 22;
   QMetaObject::invokeMethod(root,"choosePhoto",Q_ARG(QVariant,QVariant(idx)),Q_ARG(QVariant,QVariant(false)));
   root->setProperty("heat",true);
   QTimer::singleShot(1800,window,[=]{
    auto map=window->findChild<QQuickItem*>("contourMap");
    if(!map||!map->isVisible()||!map->property("status").toString().contains("px")){QCoreApplication::exit(23);return;}
    if(!window->grabWindow().save(dir+"/horizontal.png")){QCoreApplication::exit(24);return;}
    QKeyEvent press(QEvent::KeyPress,Qt::Key_H,Qt::NoModifier,"h");
    QCoreApplication::sendEvent(window,&press);
    QKeyEvent release(QEvent::KeyRelease,Qt::Key_H,Qt::NoModifier,"h");
    QCoreApplication::sendEvent(window,&release);
   });
   QTimer::singleShot(3200,window,[=]{
    if(!root->property("nearHeat").toBool()||!window->grabWindow().save(dir+"/nearest.png"))QCoreApplication::exit(25);
    else QCoreApplication::quit();
   });
  }
  if(args.contains("--review")){
   if(args.contains("--half-blink")){panel->preset(0,false);panel->set(12,.5f);}
   else if(args.contains("--blink"))panel->preset(1,false);
   else if(args.contains("--closed"))panel->preset(11,false);
   window->resize(1240,900);
   root->setProperty("wireReview",args.contains("--wire"));
   root->setProperty("review",true);
   auto counter=std::make_shared<int>(0);
   auto timer=new QTimer(window);
   QObject::connect(timer,&QTimer::timeout,window,[=]{
    int i=(*counter)++;
    if(i>0&&!window->grabWindow().save(dir+QString(args.contains("--wire")?"/wire%1.png":"/clay%1.png").arg(i)))QCoreApplication::exit(16);
    if(i>=6){timer->stop();QCoreApplication::quit();return;}
    float angles[]={0,-32,32,-90,90,180};panel->look(angles[i],0,3);
    if(args.contains("--orbital")){
     float yaw=i==5?0.f:angles[i],pitch=i==5?-20.f:0.f;
     panel->look(yaw,pitch,3);
     auto center=Spin(yaw,pitch)({yaw<0?45.f:yaw>0?-45.f:0.f,18,0},{0,0,-100});
     panel->look(-center.X,center.Y,1);
     panel->look(yaw==0?2.9f:3.6f,0,2);
    }else if(args.contains("--lid")){
     float yaw=i<3?0:angles[i-2],pitch=i==1?-20.f:i==2?20.f:0.f;
     panel->look(yaw,pitch,3);
     auto center=Spin(yaw,pitch)({46,-7,0},{0,0,-100});
     panel->look(-center.X,center.Y,1);
     panel->look(7.f,0,2);
    }else if(args.contains("--nose")||lips){
     float yaw=i==5?0.f:angles[i],pitch=i==5?-18.f:0.f;
     panel->look(yaw,pitch,3);
     auto center=Spin(yaw,pitch)({0,lips?-95.f:-54.f,32},{0,0,-100});
     panel->look(-center.X,center.Y,1);
     panel->look(5.2f,0,2);
    }
   });
   timer->start(550);
   auto path=QUrl::fromLocalFile(dir+"/candidate.obj");
   if(!panel->io(path,2).startsWith("已保存"))return 17;
  }
 }else if(bench){
  auto panel=window->findChild<Panel*>();auto view=window->findChild<Viewport*>("primary");
  if(args.contains("--candidate")){
   if(!panel||!panel->hasFit())return 18;
   panel->fitCandidate();if(panel->doc.offsets.empty())return 19;
   if(args.contains("--protect"))panel->toggleGuard();
   qInfo()<<"edits"<<panel->doc.offsets.size()<<"guard"<<panel->guarded();
  }
  bool curve=args.contains("--curve"),blink=args.contains("--blink");
  if(blink){
   if(curve||!panel||!panel->guarded())return 27;
   panel->preset(0,false);
   qInfo()<<"Blink cycle, guarded, 20 frames per cycle";
  }
  if(curve){
   auto root=window->findChild<QQuickItem*>("asrEditor");
   root->setProperty("handles",true);
   QMetaObject::invokeMethod(root,"loadGroup",Q_ARG(QVariant,QVariant("line0")));
   auto ids=panel->pointIds("line0");
   if(!panel->fineDown(ids.first(),ids))return 21;
   qInfo()<<"moving lid curve"<<ids.size();
  }
  window->resize(2540,1256);auto tick=new QElapsedTimer;auto frames=new int(0);auto samples=std::make_shared<std::vector<double>>();
  QObject::connect(window,&QQuickWindow::frameSwapped,window,[=]{
   int i=++*frames;if(i==20)tick->start();
   if(i>20)samples->push_back(tick->nsecsElapsed()/1.e6);
   if(i==200){
    auto intervals=*samples;for(int j=179;j>0;--j)intervals[j]-=intervals[j-1];
    auto sorted=intervals;std::sort(sorted.begin(),sorted.end());
    qInfo()<<"P95 ms"<<sorted[170]<<"worst ms"<<sorted.back();
    QFile log(dir+"/intervals.csv");if(log.open(QIODevice::WriteOnly|QIODevice::Truncate)){
     QTextStream out(&log);out<<"frame,ms\n";int frame=0;for(double ms:intervals)out<<++frame<<","<<ms<<"\n";
    }
    qInfo()<<"Vulkan benchmark"<<view->effectiveColorBufferSize()<<"180 frames"<<180000.0/tick->elapsed()<<"FPS";QCoreApplication::quit();return;}
   if(curve){panel->fineDrag(0,.18f*cosf(i*.12f),3,10,true,0);return;}
   if(blink){panel->set(12,.5f-.5f*cosf((i%20)*.314159265f));return;}
   panel->set(13,.5f+.48f*sinf(i*.08f));panel->look(.45f,0,0);
  },Qt::QueuedConnection);
  QTimer::singleShot(20000,&app,[]{QCoreApplication::exit(8);});
 }else if(test){QTimer::singleShot(2300,window,[=]{
  auto panel=window->findChild<Panel*>();auto view=window->findChild<Viewport*>("primary");
  if(!panel||!panel->ready()||!view||window->rendererInterface()->graphicsApi()!=QSGRendererInterface::Vulkan){qCritical()<<"backend failure";QCoreApplication::exit(4);return;}
  qInfo()<<"Vulkan"<<view->effectiveColorBufferSize()<<"meshes"<<window->findChildren<Viewport*>().size();
  panel->look(0,0,3);window->grabWindow().save(dir+(embed?"/host.png":"/studio.png"));
  auto root=view->parentItem()->parentItem();
  auto send=[&](QEvent::Type type,QPointF p){QMouseEvent event(type,p,p,window->mapToGlobal(p),type==QEvent::MouseMove?Qt::NoButton:Qt::LeftButton,type==QEvent::MouseButtonRelease?Qt::NoButton:Qt::LeftButton,Qt::NoModifier);QCoreApplication::sendEvent(window,&event);};
  int imageCount=root->property("pictures").value<QJSValue>().toVariant().toList().size();
  qInfo()<<"reference gallery"<<imageCount;
  auto nose=view->mapToScene(panel->points(view->width(),view->height(),false)[11].toPointF());
  auto gesture=[&](QPointF from,QPointF travel,Qt::MouseButton b,Qt::KeyboardModifiers mods){
   for(int step=0;step<=2;++step){
    auto pos=from+(step?travel:QPointF{});
    QMouseEvent e(step==0?QEvent::MouseButtonPress:step==1?QEvent::MouseMove:QEvent::MouseButtonRelease,
      pos,pos,window->mapToGlobal(pos),step==1?Qt::NoButton:b,step==2?Qt::NoButton:b,mods);
    QCoreApplication::sendEvent(window,&e);
   }
  };
  auto initial=panel->cameraState();
  bool overlay=root->property("overlay").toBool();
  root->setProperty("cameraLock",true);
  for(int mode=0;mode<5;++mode){
   root->setProperty("mode",mode);root->setProperty("overlay",true);
   root->setProperty("brush",mode==1?1:0);root->setProperty("adjustRef",mode==2);
   for(int j=0;j<4;j++)gesture(nose,{250,0},Qt::LeftButton,Qt::AltModifier);
   if(std::abs(panel->angle()-360)>.01||panel->cursor()!=0)qFatal("orbit %d",mode);
   gesture(nose,{60,-30},Qt::MiddleButton,Qt::NoModifier);
   if(panel->pan().x()<1)qFatal("middle pan");
   QWheelEvent wheel(nose,window->mapToGlobal(nose),{},QPoint(0,120),Qt::NoButton,Qt::NoModifier,Qt::NoScrollPhase,false);
   QCoreApplication::sendEvent(window,&wheel);if(panel->zoom()<1.1)qFatal("wheel");
   QMetaObject::invokeMethod(root,"returnCamera");
   if(initial!=panel->cameraState()||panel->cursor()!=0)qFatal("camera restore");
  }
  for(int j=0;j<6;j++){
   QMetaObject::invokeMethod(root,"presetView",Q_ARG(QVariant,QVariant(j)));
   if(panel->cam.yaw!=std::array<int,6>{0,180,-90,90,0,0}[j]||panel->cam.pitch!=(j==4?90:j==5?-90:0))qFatal("preset");
   QMetaObject::invokeMethod(root,"returnCamera");
  }
  root->setProperty("mode",0);root->setProperty("adjustRef",false);root->setProperty("cameraLock",false);root->setProperty("overlay",overlay);
  qInfo()<<"Alt 360, pan, wheel, lock/return and six views OK";
  if(panel->hasFit()){
   auto c=panel->contour("07_02");if(c.isEmpty())qFatal("outline");
   panel->fitCandidate();if(panel->doc.offsets.empty())qFatal("candidate");
   auto saved=panel->cam;
   for(int k=1;k<=6;k++){
    panel->cam.yaw=std::array<float,6>{-32,0,32,-90,180,90}[k-1];
    auto measure=panel->measureContour("07_0"+QString::number(k));
    if(measure["nearest"].toList().size()<1000||measure["nearPeak"].toDouble()>measure["rowPeak"].toDouble()+.01)qFatal("dual contour");
    qInfo()<<"dual contour"<<k<<measure["rowMean"].toDouble()<<measure["rowPeak"].toDouble()<<measure["nearMean"].toDouble()<<measure["nearPeak"].toDouble();
   }
   panel->cam=saved;
   auto result=panel->contour("07_02");
   double err=0;for(int i=0;i<result.size();i+=2)err+=std::abs(result[i].toPointF().x()-result[i+1].toPointF().x());
   qInfo()<<"candidate contour"<<result.size()/2<<2*err/result.size();
   panel->undo();
  }
  if(!panel->pointIds("all").isEmpty()){
   auto mesh=panel->rig;
   int edited=0;
   auto initial=serialize(panel->doc);
   for(auto id:panel->pointIds("all")){
    auto anchor=panel->describe(id);
    if(!anchor.value("editable").toBool())continue;
    auto get=[&]{return panel->projected({id},960,820)[0].toPointF();};
    auto start=get();
    if(!panel->fineDown(id,{id}))qFatal("fine down");
    panel->fineDrag(2,-1,2,5,false,0);
    if(!panel->fineUp(false)||(get()-start-QPointF(2,-1)).manhattanLength()>.01)qFatal("fine displacement");
    panel->undo();edited++;
   }
   if(serialize(panel->doc)!=initial)qFatal("fine history");
   qInfo()<<"verified editable GLR handles"<<edited<<"bound"<<panel->pointIds("all").size();
   for(auto id:{QString("glr.171"),QString("glr.228")}){
    QString lock=id=="glr.171"?"glr.178":"glr.235";
    panel->pinFine({lock});panel->fineDown(id,{id});panel->fineDrag(0,-2,2,8,true,0);
    if(!panel->fineUp(false))qFatal("fine mirrored drag");
    auto k=mesh->anchors[lock]["packed"].toInt();
    if(panel->doc.offsets.contains(k))qFatal("lock failed");
    auto mate=mesh->anchors[id]["mirror"].toString();
    if(!panel->doc.offsets.contains(mesh->anchors[mate]["packed"].toInt()))qFatal("mirror failed");
    panel->restore(0);
   }
   for(int i=0;i<20;i++){
    auto ids=panel->pointIds("line"+QString::number(i));
    if(ids.size()<5)qFatal("missing curve %d",i);
    panel->fineDown(ids.first(),ids);panel->fineDrag(1,-1,2,12,false,0);
    if(!panel->fineUp(false))qFatal("curve stroke");
    for(auto id:ids)if(!panel->doc.offsets.contains(mesh->anchors[id]["packed"].toInt()))qFatal("curve coverage");
    if(!panel->soften(ids,false))qFatal("smooth");
    panel->restore(0);if(serialize(panel->doc)!=initial)qFatal("curve undo");
   }
   qInfo()<<"20 curves, fairing and rollback OK";
   auto user=panel->addFine(510.25f,474.75f,960,820,true);
   if(user.isEmpty()||panel->pointIds("user").size()!=2)qFatal("custom point");
   auto pt=panel->projected({user},960,820)[0].toPointF();
   if((pt-QPointF(510.25,474.75)).manhattanLength()>.01)qFatal("barycentric");
   panel->fineDown(user,{user});panel->fineDrag(0,-3,2,6,true,2);panel->fineUp(false);
   Doc read;if(!parse(serialize(panel->doc),read)||read.custom!=panel->doc.custom)qFatal("custom roundtrip");
   panel->restore(0);qInfo()<<"eye lip pin mirror, normal and custom barycentric save OK";
   QMetaObject::invokeMethod(root,"loadGroup",Q_ARG(QVariant,QVariant("eyes")));
   QCoreApplication::processEvents();window->grabWindow().save(dir+"/eyes.png");
   QMetaObject::invokeMethod(root,"loadGroup",Q_ARG(QVariant,QVariant("base")));
  }
  int hits=0;
  auto center=[&](int i){return panel->points(960,820,false)[i].toPointF();};
  for(int yaw:{0,45,-45,90}){
   panel->look(yaw,0,3);
   for(int i=0;i<30;i++)for(auto delta:{QPointF(8,0),QPointF(-8,0),QPointF(0,8),QPointF(0,-8)}){
    auto start=center(i),right=center(7);
    panel->pointDown(i,960,820);panel->localDrag(i,delta.x(),delta.y(),2,20,false,false);
    if(!panel->pointUp(960,820,false,false))qFatal("no local motion");
    if((center(i)-start-delta).manhattanLength()>.01)qFatal("off target %d",i);
    if(i==6&&(center(7)-right).manhattanLength()>.01)qFatal("other corner moved");
    hits++;panel->undo();
   }
  }
  qInfo()<<"local hit count"<<hits;
  panel->look(0,0,3);
  auto right=center(7);
  panel->pointDown(6,960,820);panel->localDrag(6,8,0,2,18,true,false);panel->pointUp(960,820,false,false);
  if(std::abs((center(7)-right).x()+8)>.01)qFatal("mirror");
  panel->undo();panel->pin(7);panel->pointDown(6,960,820);panel->localDrag(6,8,0,2,18,true,false);panel->pointUp(960,820,false,false);
  if((center(7)-right).manhattanLength()>.01)qFatal("pin");
  Doc tmp;if(!parse(serialize(panel->doc),tmp)||tmp.offsets.size()!=panel->doc.offsets.size()||!tmp.locks.contains(7))qFatal("layer");
  panel->restore(0);qInfo()<<"mirror, pin and local offset persistence OK";
  auto p=center(11)+QPointF(16,6);
  for(int mode=1;mode<=5;mode++){
   if(!panel->brushDown(mode,p.x(),p.y(),960,820))qFatal("surface pick");
   auto old=panel->cursor();
   for(int j=1;j<=4;j++)panel->dab(p.x()+j,p.y(),1,0,960,820,20);
   panel->brushUp(false);
   if(panel->cursor()!=old+1||panel->doc.detail.isEmpty())qFatal("brush %d failed",mode);
  }
  auto brushData=serialize(panel->doc);
  panel->blend(0);if(!panel->doc.combined().isEmpty())qFatal("mute");
  panel->blend(1);panel->eraseDetail();panel->undo();
  if(brushData!=serialize(panel->doc))qFatal("brush undo");
  Doc layer;if(!parse(brushData,layer)||serialize(layer)!=brushData)qFatal("brush save");
  qInfo()<<"5 brushes, detail blend, undo and save OK"<<layer.detail.size();
  panel->restore(0);
  auto saved=panel->doc.a;
  send(QEvent::MouseButtonPress,nose);send(QEvent::MouseButtonRelease,nose);
  if(panel->cursor()!=0||root->property("selectedPoint").toInt()!=11)qFatal("selection");
  send(QEvent::MouseButtonPress,nose);
  for(int j=1;j<=5;j++)send(QEvent::MouseMove,nose+QPointF(0,-j*1.6));
  send(QEvent::MouseButtonRelease,nose+QPointF(0,-8));
  if(panel->cursor()!=1||!panel->history().last().startsWith("@11|")||panel->doc.offsets.empty())qFatal("gesture");
  qInfo()<<"drag record"<<panel->history().last();
  root->setProperty("logOpen",true);
  QEventLoop demo;QTimer::singleShot(565,&demo,&QEventLoop::quit);demo.exec();
  window->grabWindow().save(dir+"/gesture.png");
  auto rec=root->mapToScene(QPointF(80,148));
  send(QEvent::MouseButtonPress,rec);send(QEvent::MouseButtonRelease,rec);
  if(panel->cursor()!=0||panel->doc.a!=saved)qFatal("rewind action");
  panel->undo(true);if(panel->cursor()!=1||panel->doc.offsets.empty())qFatal("redo gesture");
  panel->restore(0);root->setProperty("logOpen",false);
  auto language=root->findChild<QQuickItem*>("language");auto lang=language->mapToScene(QPointF(20,17));
  send(QEvent::MouseButtonPress,lang);send(QEvent::MouseButtonRelease,lang);if(!root->property("cn").toBool())qFatal("translation");
  QTemporaryDir sandbox(dir+"/asr-test-XXXXXX");
  if(!sandbox.isValid())qFatal("test folder");
  QString testImg=sandbox.path()+"/test.png";QImage testImage(160,190,QImage::Format_RGB32);testImage.fill(QColor("#9496a3"));
  if(!testImage.save(testImg))qFatal("test fixture");
  auto file=QUrl::fromLocalFile(testImg);
  QVariant urls=QVariantList{file.toString()};
  QMetaObject::invokeMethod(root,"addImages",Q_ARG(QVariant,urls));
  if(!root->property("adjustRef").toBool())qFatal("image import");
  auto countImports=[&]{return root->property("imports").value<QJSValue>().toVariant().toList().size();};auto loc=view->mapToScene(QPointF(70,140));send(QEvent::MouseButtonPress,loc);send(QEvent::MouseMove,loc+QPointF(50,20));send(QEvent::MouseButtonRelease,loc+QPointF(50,20));
  if(root->property("shiftX").toDouble()<5)qFatal("reference drag");
  panel->restore(0);if(countImports()!=0)qFatal("undo import");
  panel->restore(2);if(countImports()!=1||root->property("shiftX").toDouble()<5)qFatal("redo import");
  auto local=QUrl::fromLocalFile(sandbox.filePath("history.asrp"));
  panel->look(14,0,3);panel->mark();panel->set(0,.25);panel->undo();
  auto labels=panel->history();panel->io(local,3);panel->restore(0);panel->reset();panel->io(local,0);
  if(panel->history()!=labels||panel->cursor()!=2||countImports()!=1||panel->angle()!=14||root->property("shiftX").toDouble()<5)qFatal("project rewind");
  panel->undo(true);if(panel->get(0)!=.25f)qFatal("project redo");
  if(!panel->backup()||!panel->readProject(EditorRig::file(panel->recoveryFile)))qFatal("recovery");
  qInfo()<<"recovery OK";
  qInfo()<<"project camera, imports, alignment, history and redo OK";
  panel->restore(0);root->setProperty("columns",1);
  qInfo()<<"language, image import, history rewind and redo OK";
  QPointF smile=window->width()>0?root->mapToScene(QPointF(root->width()-138,153)):QPointF{};
  send(QEvent::MouseButtonPress,smile);send(QEvent::MouseButtonRelease,smile);
  if(panel->get(13)!=1)qFatal("QML card did not drive smile");
  root->setProperty("tab",0);QCoreApplication::processEvents();auto slider=root->mapToScene(QPointF(root->width()-184,505));
  send(QEvent::MouseButtonPress,slider);send(QEvent::MouseMove,slider+QPointF(49,0));send(QEvent::MouseButtonRelease,slider+QPointF(49,0));
  qInfo()<<"slider"<<panel->get(0);if(panel->get(0)<.1f)qFatal("QML slider did not update");
  root->setProperty("selected",-1);root->setProperty("migrated",true);root->setProperty("page",1);root->setProperty("tab",0);root->setProperty("day",true);root->setProperty("handles",true);
  root->setProperty("overlay",false);
  if(panel->generic()){for(int j=0;j<8;j++){panel->seek(30*j);panel->preset(j,false);panel->key(false);}panel->seek(0);}
  else{auto err=panel->io(QUrl::fromLocalFile(dir+"/Characters/Studio-demo.ya14"),0);qInfo()<<err;}
  if(panel->doc.frames.size()!=8)qFatal("bad sample");
  auto origin=panel->doc;
  panel->drag(6,8,0,2);
  auto shape=panel->doc.a;if(shape==origin.a)qFatal("mouth drag");
  for(int t=0;t<=420;t++){
   panel->seek(t);
   for(int i=0;i<184;i++)if((i<12||i>=159)&&shape[i]!=panel->get(i))qFatal("shape drift");
  }
  panel->doc=origin;panel->seek(0);qInfo()<<"421 frames x 37 identity values unchanged";
  auto playButton=root->findChild<QQuickItem*>("playCircle");if(!playButton)qFatal("missing circle");
  auto posPlay=playButton->mapToScene(QPointF(19,19));auto click=[&]{send(QEvent::MouseButtonPress,posPlay);send(QEvent::MouseButtonRelease,posPlay);};
  auto before=panel->doc.a;click();QEventLoop wait;QTimer::singleShot(395,&wait,&QEventLoop::quit);wait.exec();click();
  int stop=panel->frame();if(stop<=1||before==panel->doc.a)qFatal("no playback");
  QTimer::singleShot(124,&wait,&QEventLoop::quit);wait.exec();if(stop!=panel->frame())qFatal("pause failed");
  qInfo()<<"play and pause OK at"<<stop;
  auto data=serialize(panel->doc);Doc check;if(!parse(data,check)||check.a!=panel->doc.a||check.frames!=panel->doc.frames)qFatal("roundtrip");
  panel->mark();panel->drag(6,0,-5,2);if(panel->doc.a==check.a)qFatal("solver");panel->undo();if(panel->doc.a!=check.a)qFatal("undo");
  qInfo()<<"asset, drag, undo OK";root->setProperty("selected",13);panel->preset(13,!panel->generic());panel->look(-32,0,3);
  auto xyz=panel->rig->eval(panel->doc.a);
  auto doc0=panel->doc;
  for(int i=0;i<30;i++){panel->doc=doc0;panel->look(i==25||i==14?-90:0,0,3);panel->drag(i,3,-4,2);if(panel->doc.a==doc0.a)qFatal("inactive handle %d",i);}
  panel->doc=doc0;panel->look(-32,0,3);qInfo()<<"30 handles changed pose";
  root->setProperty("logOpen",true);
  QFile pos(dir+"/qt-pose.raw"),mesh(dir+"/qt-xyz.raw");
  if(pos.open(QFile::WriteOnly)&&mesh.open(QFile::WriteOnly)){pos.write((char*)panel->doc.a.data(),184*4);mesh.write((char*)xyz.data(),xyz.size()*12);}
  QTimer::singleShot(700,window,[=]{window->grabWindow().save(dir+(embed?"/hostA.png":"/pose.png"));QCoreApplication::quit();});
 });QTimer::singleShot(45000,&app,[]{QCoreApplication::exit(6);});}
 return app.exec();
}
