#include "live_mesh.h"
#include <QQmlApplicationEngine>
#include <QQmlContext>
#include <QQuickWindow>
#include <QGuiApplication>
#include <QIcon>
#include <QTimer>
#include <QtEndian>

std::shared_ptr<Snapshot> Snapshot::read(const QByteArray &packet) {
    static_assert(Q_BYTE_ORDER==Q_LITTLE_ENDIAN && sizeof(V)==12);
    const bool extended=packet.startsWith("ASRQUAD2");
    if (packet.size()<84 || (!extended && !packet.startsWith("ASRQUAD1"))) return {};
    auto p=packet.constData();
    auto n=qFromLittleEndian<quint32>(p+8);
    auto m=qFromLittleEndian<quint32>(p+12);
    auto g=qFromLittleEndian<quint32>(p+16);
    if (n<4 || !m || n>500000 || m>500000 || g>4096)
        return {};
    const auto offset=84+12*n+16*m+12*g;
    if(packet.size()<offset+(extended?8:0)) return {};
    const auto nt=extended?qFromLittleEndian<quint32>(p+offset):0u;
    const auto ne=extended?qFromLittleEndian<quint32>(p+offset+4):0u;
    if(nt>500000 || ne>2000000 || packet.size()!=offset+(extended?8:0)+12*nt+8*ne) return {};
    QCryptographicHash digest(QCryptographicHash::Sha256);
    digest.addData(QByteArrayView(p,52));
    digest.addData(QByteArrayView(p+84,packet.size()-84));
    if (packet.mid(52,32)!=digest.result()) return {};
    auto next=std::make_shared<Snapshot>();
    next->hash=digest.result();
    next->name=QString::fromLatin1(packet.mid(20,32).split('\0').first()).trimmed();
    if (next->name.isEmpty()) return {};
    for (QChar ch:next->name) if(ch.unicode()<32 || ch.unicode()>126) return {};
    next->positions.resize(n);
    std::memcpy(next->positions.data(), p+84, 12*n);
    for(auto v:next->positions)
        for(float x:{v.X,v.Y,v.Z}) if(!std::isfinite(x)||std::abs(x)>2000.f) return {};
    auto &q=next->quads;
    q.resize(4*m);
    std::memcpy(q.data(), p+84+12*n,16*m);
    next->edges.resize(n);
    next->tris.reserve(6*m);
    next->lines.reserve(8*m);
    for(size_t i=0; i<q.size(); i+=4) {
        for(size_t k=0;k<4;k++) {
            auto a=q[i+k], b=q[i+(k+1)%4];
            if(a>=n || b>=n || a==b || a==q[i+(k+2)%4]) return {};
            next->edges[a].push_back(b);
            next->edges[b].push_back(a);
            next->lines.insert(next->lines.end(), {a,b});
        }
        next->tris.insert(next->tris.end(), {q[i],q[i+1],q[i+2],q[i],q[i+2],q[i+3]});
    }
    // Validate against quad adjacency first, before adding the eye triangles.
    if(ne) {
        auto &cage=next->cage;
        cage.resize(ne*2);
        std::memcpy(cage.data(),p+offset+8+12*nt,ne*8);
        for(size_t i=0;i<cage.size();i+=2) {
            auto a=cage[i],b=cage[i+1];
            if(a>=n || b>=n || a==b) return {};
            auto &row=next->edges[a];
            if(std::find(row.begin(),row.end(),int(b))==row.end()) return {};
        }
    }
    if(nt) {
        auto &t=next->tris;
        const size_t begin=t.size();
        t.resize(begin+nt*3);
        std::memcpy(t.data()+begin,p+offset+8,12*nt);
        for(size_t i=begin;i<t.size();i+=3) {
            for(int j=0;j<3;j++) {
                const auto a=t[i+j], b=t[i+(j+1)%3];
                if(a>=n || b>=n || a==b) return {};
                next->edges[a].push_back(b);
                next->edges[b].push_back(a);
                next->lines.insert(next->lines.end(),{a,b});
            }
        }
    }
    for(auto &row:next->edges) {
        std::sort(row.begin(),row.end());
        row.erase(std::unique(row.begin(),row.end()),row.end());
        if(row.size()>1024) return {};
    }
    next->guides.resize(g*3);
    if(g) std::memcpy(next->guides.data(),p+84+12*n+16*m,12*g);
    for(size_t i=0;i<g*3;i+=3) {
        auto a=next->guides[i],b=next->guides[i+1],tag=next->guides[i+2];
        if(a>=n || b>=n || tag<1 || tag>2) return {};
        auto &row=next->edges[a];
        if(!std::binary_search(row.begin(),row.end(),int(b))) return {};
    }
    return next;
}

QString LiveView::reload(bool baseline) {
    QFile file(QCoreApplication::applicationDirPath()+(baseline?"/reference.asrq":"/live.asrq"));
    if(!file.open(QIODevice::ReadOnly)) return "WAIT";
    if(file.size()<84 || file.size()>36100000) return "INVALID";
    auto data=file.readAll();
    file.close();
    if(mesh && data.mid(52,32)==mesh->hash) {
        QCryptographicHash check(QCryptographicHash::Sha256);
        check.addData(QByteArrayView(data.constData(),52));
        if(data.size()<84) return "INVALID";
        check.addData(QByteArrayView(data.constData()+84,data.size()-84));
        return check.result()==mesh->hash ? "OK" : "INVALID";
    }
    auto next=Snapshot::read(data);
    if(!next) return "INVALID";
    mesh=next;
    revision=mesh->name;
    vertices=int(mesh->positions.size());
    quads=int(mesh->quads.size()/4);
    cageEdges=int(mesh->cage.size()/2);
    extraTriangles=int(mesh->tris.size()/3)-2*quads;
    qInfo()<<"Loaded"<<cageEdges<<extraTriangles<<revision<<vertices<<quads<<mesh->guides.size()/3<<cam.yaw<<cam.pitch<<cam.zoom<<cam.dx<<cam.dy;
    emit loaded();
    update();
    return "OK";
}

int main(int argc,char **argv) {
    QGuiApplication app(argc,argv);
    auto dir=app.applicationDirPath();
    app.setWindowIcon(QIcon(dir+"/AOEM.ico"));
    static QFile log(dir+"/live.log");
    if(log.open(QIODevice::WriteOnly|QIODevice::Append))
        qInstallMessageHandler([](QtMsgType,const QMessageLogContext&,const QString& s){
            log.write(s.toUtf8()+"\n");log.flush();
        });
    QQuickWindow::setGraphicsApi(QSGRendererInterface::Vulkan);
    qmlRegisterType<LiveView>("AOEM.ASR",1,0,"LiveView");
    QQmlApplicationEngine engine;
    engine.load(QUrl("qrc:/ui/live_shell.qml"));
    if(engine.rootObjects().isEmpty()) return 2;
    auto window=qobject_cast<QQuickWindow*>(engine.rootObjects().first());
    if(!window) return 3;
    if(app.arguments().contains("--cage-check")) {
        const char *actions[]={"toggleEdges","toggleWire","toggleWire","compareViews","compareViews",""};
        for(int i=0;i<6;++i) QTimer::singleShot(1900+i*1200,window,[=]{
            window->grabWindow().save(dir+QString("/cage%1.png").arg(i));
            if(i==5) QCoreApplication::quit();
            else QMetaObject::invokeMethod(window,actions[i]);
        });
    } else if(app.arguments().contains("--check")) {
        for(int i=0;i<5;++i) QTimer::singleShot(1800+i*1650,window,[=]{
            window->grabWindow().save(dir+QString("/test%1.png").arg(i));
            if(i==1||i==2) QMetaObject::invokeMethod(window,"toggleWire");
            if(i==4) QCoreApplication::quit();
        });
    }
    return app.exec();
}
