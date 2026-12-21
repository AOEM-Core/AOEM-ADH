#pragma once
#include "math69.h"
#include <QCoreApplication>
#include <QCryptographicHash>
#include <QFile>
#include <QtQuick/QQuickRhiItem>
#include <memory>

struct Vertex {
    V p, n;
    float x, cut, wire, alpha;
};
inline float dot3(V a, V b) { return a.X*b.X + a.Y*b.Y + a.Z*b.Z; }

struct Snapshot {
    std::vector<V> positions;
    std::vector<uint32_t> quads, tris, lines, guides, cage;
    std::vector<std::vector<int>> edges;
    // Separate draw lists only; do not reorder any packet geometry.
    std::array<std::vector<uint32_t>,2> globes;
    QString name;
    QByteArray hash;

    static std::shared_ptr<Snapshot> read(const QByteArray &packet);
};

class LiveView : public QQuickRhiItem {
    Q_OBJECT
    Q_PROPERTY(bool wire MEMBER wire NOTIFY changed)
    Q_PROPERTY(bool showGlobes MEMBER showGlobes NOTIFY changed)
    Q_PROPERTY(bool hasGlobes MEMBER hasGlobes NOTIFY loaded)
    Q_PROPERTY(int guideMode MEMBER guideMode NOTIFY changed)
    Q_PROPERTY(int outerSegments MEMBER outerSegments NOTIFY loaded)
    Q_PROPERTY(int contactSegments MEMBER contactSegments NOTIFY loaded)
    Q_PROPERTY(bool allEdges MEMBER allEdges NOTIFY changed)
    Q_PROPERTY(int cageEdges MEMBER cageEdges NOTIFY loaded)
    Q_PROPERTY(int extraTriangles MEMBER extraTriangles NOTIFY loaded)
    Q_PROPERTY(bool lighting MEMBER lighting NOTIFY changed)
    Q_PROPERTY(QString revision MEMBER revision NOTIFY loaded)
    Q_PROPERTY(int vertices MEMBER vertices NOTIFY loaded)
    Q_PROPERTY(int quads MEMBER quads NOTIFY loaded)
public:
    std::shared_ptr<const Snapshot> mesh;
    Camera cam;
    V anchor{};
    bool hasAnchor=false, focused=false;
    bool findAnchor() {
        // Anchor the first available snapshot once. Comparisons and live
        // refreshes must never recenter an eye that has moved.
        if(hasAnchor) return true;
        if(!mesh) return false;
        V sum{};
        int n=0;
        for(size_t i=0;i<mesh->guides.size();i+=3) {
            if(mesh->guides[i+2]!=1) continue;
            auto a=mesh->positions[mesh->guides[i]], b=mesh->positions[mesh->guides[i+1]];
            if(a.X+b.X<=0.f) continue;
            sum+=(a+b)*.5f;
            ++n;
        }
        if(!n) return false;
        anchor=sum*(1.f/n);
        hasAnchor=true;
        return true;
    }
    V focusPosition() const {
        return Spin(cam.yaw,cam.pitch)(anchor,{0,0,-100});
    }
    Q_INVOKABLE void profile(float yaw) {
        if(!findAnchor()) return;
        focused=true;
        cam={yaw,0,6.65f,0,0};
        const V center=focusPosition();
        cam.dx=-center.X;
        cam.dy=-center.Y;
        update();
    }
    QString revision;
    int vertices=0, quads=0, cageEdges=0, extraTriangles=0;
    int guideMode=0, outerSegments=0, contactSegments=0;
    bool wire=true, lighting=true, allEdges=false;
    bool showGlobes=false, hasGlobes=false;
    LiveView() {
        setAlphaBlending(true);
        connect(this, &LiveView::changed, this, &LiveView::update);
    }
    QQuickRhiItemRenderer *createRenderer() override;
    Q_INVOKABLE QString reload(bool baseline, bool use09);
    Q_INVOKABLE void look(float dx, float dy, int mode) {
        if (mode==0) {
            V before=focusPosition();
            cam.yaw+=dx*.36f; cam.pitch+=dy*.36f;
            if(focused) {
                V diff=before-focusPosition();
                cam.dx+=diff.X; cam.dy+=diff.Y;
            }
        }
        if (mode==1) {
            const float k=std::max(.001f,float(std::min(width()/340.,height()/410.))*cam.zoom);
            cam.dx+=dx/k; cam.dy-=dy/k;
        }
        if (mode==2) cam.zoom=std::clamp(cam.zoom*dx,.4f,10.f);
        if (mode==3) {focused=false; cam={dx,0,dy,0,0};}
        update();
    }
signals:
    void changed();
    void loaded();
};
