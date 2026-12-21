#include "Panel.h"
#include <QQmlApplicationEngine>
#include <QQmlContext>
#include <QQuickWindow>
#include <QGuiApplication>
#include <QIcon>
#include <QTimer>
int main(int argc,char** argv){
 QGuiApplication app(argc,argv);
 auto dir=app.applicationDirPath();
 app.setWindowIcon(QIcon(dir+"/AOEM.ico"));
 static QFile log(dir+"/live.log");
 if(log.open(QIODevice::WriteOnly|QIODevice::Append))
  qInstallMessageHandler([](QtMsgType,const QMessageLogContext&,const QString& s){log.write(s.toUtf8()+"\n");log.flush();});
 QQuickWindow::setGraphicsApi(QSGRendererInterface::Vulkan);
 registerAsr();QQmlApplicationEngine engine;
 engine.rootContext()->setContextProperty("assetRoot",QUrl::fromLocalFile(dir+"/"));
 engine.load(QUrl("qrc:/shell/Main.qml"));
 if(engine.rootObjects().isEmpty())return 2;
 auto win=qobject_cast<QQuickWindow*>(engine.rootObjects().first());
 if(!win)return 3;
 if(app.arguments().contains("--check")){
  for(int i=0;i<3;++i)QTimer::singleShot(1700+i*1700,win,[=]{
   win->grabWindow().save(dir+QString("/test%1.png").arg(i));
   if(i==2)QCoreApplication::quit();
  });
 }
 return app.exec();
}
