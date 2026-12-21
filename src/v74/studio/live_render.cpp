#include "live_mesh.h"
#include <rhi/qrhi.h>
#include "light69.h"

class LiveRenderer : public QQuickRhiItemRenderer {
    std::shared_ptr<const Snapshot> mesh;
    Camera camera;
    int guideMode=0;
    bool showGlobes=false;
    bool allEdges=false,wire=false,lighting=false,upload=true;
    std::unique_ptr<QRhiBuffer> vb,ib;
    std::unique_ptr<QRhiShaderResourceBindings> bindings;
    std::unique_ptr<QRhiGraphicsPipeline> fill,line,guide,depth,glaze;
    // Check the bounds of the two actual rotated surfaces. If they overlap
    // in the view plane, display only the one closer to the camera.
    std::pair<int,int> globeRange(const std::vector<V> &rotated) const {
        struct Bounds {
            float x0=1e6f,x1=-1e6f,y0=1e6f,y1=-1e6f,z0=1e6f,z1=-1e6f;
            void add(V p) {
                x0=std::min(x0,p.X); x1=std::max(x1,p.X);
                y0=std::min(y0,p.Y); y1=std::max(y1,p.Y);
                z0=std::min(z0,p.Z); z1=std::max(z1,p.Z);
            }
        } a,b;
        auto &g=mesh->globes;
        for(auto i:g[0]) a.add(rotated[i]);
        for(auto i:g[1]) b.add(rotated[i]);
        const int first=int(g[0].size()), second=int(g[1].size());
        if(a.x1<b.x0 || b.x1<a.x0 || a.y1<b.y0 || b.y1<a.y0)
            return {0,first+second};
        if(a.z0+a.z1>b.z0+b.z1) return {0,first};
        return {first,second};
    }
    std::vector<float> occlusion;

    void synchronize(QQuickRhiItem *q) override {
        auto v=static_cast<LiveView*>(q);
        if(mesh!=v->mesh) {
            mesh=v->mesh;
            occlusion.clear();
            upload=true;
        }
        guideMode=v->guideMode;
        showGlobes=v->hasGlobes && v->showGlobes;
        camera=v->cam; allEdges=v->allEdges; wire=v->wire; lighting=v->lighting;
    }
    static QShader shader(QString file) {
        QFile f(":/asr/"+file+".qsb");
        if(!f.open(QIODevice::ReadOnly)) qFatal("Missing shader");
        return QShader::fromSerialized(f.readAll());
    }
    void initialize(QRhiCommandBuffer*) override {
        if(fill && fill->rhi()==rhi() && fill->sampleCount()==renderTarget()->sampleCount()) return;
        vb.reset();ib.reset();upload=true;
        bindings.reset(rhi()->newShaderResourceBindings());
        if(!bindings->create()) qFatal("RHI bindings");
        QRhiVertexInputLayout layout;
        layout.setBindings({{sizeof(Vertex)}});
        using At=QRhiVertexInputAttribute;
        layout.setAttributes({{0,0,At::Float3,0},{0,1,At::Float3,12},{0,2,At::Float4,24}});
        auto vs=shader("skin.vert"),fs=shader("skin.frag");
        auto blue=shader("globe.frag");
        using GP=QRhiGraphicsPipeline;
        for(auto ptr:{&fill,&line,&guide,&depth,&glaze}) {
            ptr->reset(rhi()->newGraphicsPipeline());
            auto p=ptr->get();
            p->setShaderStages({{QRhiShaderStage::Vertex,vs},{QRhiShaderStage::Fragment,ptr==&glaze ? blue : fs}});
            p->setVertexInputLayout(layout);p->setShaderResourceBindings(bindings.get());
            p->setRenderPassDescriptor(renderTarget()->renderPassDescriptor());
            p->setSampleCount(renderTarget()->sampleCount());
            p->setDepthTest(true);p->setDepthWrite(true);
            p->setDepthOp(QRhiGraphicsPipeline::LessOrEqual);
            if(ptr==&line) p->setTopology(QRhiGraphicsPipeline::Lines);
            if(ptr==&depth || ptr==&glaze) {
                GP::TargetBlend blend;
                if(ptr==&depth) {
                    blend.colorWrite=GP::ColorMask();
                } else {
                    p->setDepthOp(GP::Equal);
                    p->setDepthWrite(false);
                    blend.enable=true; // one, one minus source alpha
                }
                p->setTargetBlends({blend});
            }
            if(ptr==&guide || ptr==&glaze) {
                // The pass starts with stencil zero. Mark guide coverage,
                // then accept each remaining sample at most once.
                GP::StencilOpState stencil;
                stencil.compareOp=ptr==&glaze ? GP::Equal : GP::Always;
                stencil.passOp=GP::IncrementAndClamp;
                p->setStencilTest(true);
                p->setFlags(GP::UsesStencilRef);
                p->setStencilFront(stencil);
                p->setStencilBack(stencil);
            }
            if(!p->create()) qFatal("RHI pipeline");
        }
    }
    void render(QRhiCommandBuffer *cb) override {
        if(!mesh || !fill) {
            cb->beginPass(renderTarget(),QColor(0,0,0,0),{1,0});
            cb->endPass();
            return;
        }
        auto upd=rhi()->nextResourceUpdateBatch();
        const auto &q=mesh->quads;
        const int n=int(mesh->positions.size());
        const int guideCapacity=int(mesh->guides.size()/3)*6;
        const int indexOffset=int(mesh->tris.size()*sizeof(uint32_t));
        const bool cageMode=wire && !allEdges && !mesh->cage.empty();
        const int lineBytes=int(mesh->lines.size()*sizeof(uint32_t));
        const int cageBytes=int(mesh->cage.size()*sizeof(uint32_t));
        const int globeOffset=indexOffset+lineBytes+cageBytes;
        if(upload) {
            const int vertexBytes=(n*2+guideCapacity)*sizeof(Vertex);

            vb.reset(rhi()->newBuffer(QRhiBuffer::Dynamic,QRhiBuffer::VertexBuffer,vertexBytes));
            const int globeBytes=int(mesh->globes[0].size()+mesh->globes[1].size())*sizeof(uint32_t);
            ib.reset(rhi()->newBuffer(QRhiBuffer::Immutable,QRhiBuffer::IndexBuffer,globeOffset+globeBytes));
            if(!vb->create()||!ib->create()) qFatal("RHI mesh buffer");
            upd->uploadStaticBuffer(ib.get(),0,indexOffset,mesh->tris.data());
            upd->uploadStaticBuffer(ib.get(),indexOffset,lineBytes,mesh->lines.data());
            if(cageBytes) upd->uploadStaticBuffer(ib.get(),indexOffset+lineBytes,cageBytes,mesh->cage.data());
            int at=globeOffset;
            for(const auto &eye:mesh->globes) {
                int bytes=int(eye.size())*sizeof(uint32_t);
                if(bytes) upd->uploadStaticBuffer(ib.get(),at,bytes,eye.data());
                at+=bytes;
            }
            upload=false;
        }
        auto sz=renderTarget()->pixelSize();
        auto v=mesh->positions;
        Spin spin(camera.yaw,camera.pitch);
        for(auto &p:v) p=spin(p,{0,0,-100});
        std::vector<Vertex> verts(wire?n*2+guideCapacity:n);
        for(int i=0;i<q.size();i+=4) {
            V normal=(v[q[i+2]]-v[q[i]]).cross(v[q[i+3]]-v[q[i+1]]);
            for(int j=0;j<4;j++) verts[q[i+j]].n+=normal;
        }
        for(size_t i=(q.size()/4)*6;i<mesh->tris.size();i+=3) {
            auto a=mesh->tris[i],b=mesh->tris[i+1],c=mesh->tris[i+2];
            V normal=(v[b]-v[a]).cross(v[c]-v[a]);
            verts[a].n+=normal;verts[b].n+=normal;verts[c].n+=normal;
        }
        float scale=qMin(sz.width()/340.f,sz.height()/410.f)*camera.zoom;
        float sx=scale*2/sz.width(),sy=scale*(rhi()->isYUpInNDC()?2:-2)/sz.height();
        for(int i=0;i<n;i++) {
            auto &w=verts[i];
            w.p={(v[i].X+camera.dx)*sx,(v[i].Y+camera.dy)*sy,.5f-v[i].Z/1600};
            w.alpha=1;
        }
        if(lighting && !wire) {
            if(occlusion.empty()) {
                Cavity().apply(*mesh,v,verts);
                for(auto &p:verts) occlusion.push_back(p.wire);
            } else for(int i=0;i<n;i++) verts[i].wire=occlusion[i];
            softKey(*mesh,v,verts);
        }
        int visibleGuides=0;
        if(wire) {
            for(int i=0;i<n;i++) {
                auto &w=verts[n+i]; w=verts[i]; w.wire=1; w.p.Z-=.00019f;
            }
            // A narrow strip follows each projected mesh edge. Rim strips obey
            // the wire depth test. Only the explicit contact overlay is X-ray.
            for(size_t j=0;guideMode!=2 && j<mesh->guides.size();j+=3) {
                const auto tag=mesh->guides[j+2];
                const bool contact=tag==3;
                if(contact!=(guideMode==1)) continue;
                const auto a=verts[n+mesh->guides[j]], b=verts[n+mesh->guides[j+1]];
                const float dx=(b.p.X-a.p.X)*sz.width(), dy=(b.p.Y-a.p.Y)*sz.height();
                const float length=std::hypot(dx,dy);
                if(length<1e-6f) continue;
                const float width=contact?2.7f:2.1f;
                for(int corner:{0,1,2,2,1,3}) {
                    const float step=(corner&1?width:-width)/length;
                    const float cap=(corner&2?.65f:-.65f)/length;
                    auto &w=verts[n*2+visibleGuides++];
                    w=(corner&2)?b:a;
                    w.p.X+=(cap*dx-step*dy)/sz.width();
                    w.p.Y+=(cap*dy+step*dx)/sz.height();
                    w.p.Z=contact?.0001f:w.p.Z-.00005f;
                    w.x=float(tag);
                }
            }
        }
        upd->updateDynamicBuffer(vb.get(),0,verts.size()*sizeof(Vertex),verts.data());
        cb->beginPass(renderTarget(),QColor(0,0,0,0),{1,0},upd);
        // Put the overlay in its own depth interval. Vertex positions and
        // projection remain identical to those used for opaque rendering.
        const QRhiViewport faceRect(0,0,float(sz.width()),float(sz.height()),.25f,1.f);
        QRhiCommandBuffer::VertexInput input(vb.get(),0);
        for(int i=0;i<(wire?2:1);i++) {
            cb->setGraphicsPipeline(i?line.get():fill.get());
            cb->setViewport(faceRect); cb->setShaderResources();
            input.second=i?quint32(n*sizeof(Vertex)):0;
            cb->setVertexInput(0,1,&input,ib.get(),i?indexOffset+(cageMode?lineBytes:0):0,QRhiCommandBuffer::IndexUInt32);
            cb->drawIndexed(i?(cageMode?mesh->cage.size():mesh->lines.size()):mesh->tris.size());
        }
        if(visibleGuides) {
            cb->setGraphicsPipeline(guide.get());
            cb->setStencilRef(0);
            cb->setViewport(faceRect);
            cb->setShaderResources();
            input.second=quint32(2*n*sizeof(Vertex));
            cb->setVertexInput(0,1,&input);
            cb->draw(visibleGuides);
        }
        if(showGlobes) {
            const auto [start,count]=globeRange(v);
            input.second=0;
            for(auto pipeline:{depth.get(),glaze.get()}) {
                cb->setGraphicsPipeline(pipeline);
                if(pipeline==glaze.get()) cb->setStencilRef(0);
                cb->setViewport({0,0,float(sz.width()),float(sz.height()),0.f,.24f});
                cb->setShaderResources();
                cb->setVertexInput(0,1,&input,ib.get(),globeOffset,QRhiCommandBuffer::IndexUInt32);
                cb->drawIndexed(count,1,start);
            }
        }
        cb->endPass();
    }
};

QQuickRhiItemRenderer *LiveView::createRenderer(){return new LiveRenderer;}
