#include "live_mesh.h"
#include <rhi/qrhi.h>
#include "light69.h"

class LiveRenderer : public QQuickRhiItemRenderer {
    std::shared_ptr<const Snapshot> mesh;
    Camera camera;
    bool allEdges=false,wire=false,lighting=false,upload=true;
    std::unique_ptr<QRhiBuffer> vb,ib;
    std::unique_ptr<QRhiShaderResourceBindings> bindings;
    std::unique_ptr<QRhiGraphicsPipeline> fill,line;
    std::vector<float> occlusion;

    void synchronize(QQuickRhiItem *q) override {
        auto v=static_cast<LiveView*>(q);
        if(mesh!=v->mesh) {
            mesh=v->mesh;
            occlusion.clear();
            upload=true;
        }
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
        for(auto ptr:{&fill,&line}) {
            ptr->reset(rhi()->newGraphicsPipeline());
            auto p=ptr->get();
            p->setShaderStages({{QRhiShaderStage::Vertex,vs},{QRhiShaderStage::Fragment,fs}});
            p->setVertexInputLayout(layout);p->setShaderResourceBindings(bindings.get());
            p->setRenderPassDescriptor(renderTarget()->renderPassDescriptor());
            p->setSampleCount(renderTarget()->sampleCount());
            p->setDepthTest(true);p->setDepthWrite(true);
            p->setDepthOp(QRhiGraphicsPipeline::LessOrEqual);
            if(ptr==&line) p->setTopology(QRhiGraphicsPipeline::Lines);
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
        const int guideCount=int(mesh->guides.size()/3)*2;
        const int indexOffset=int(mesh->tris.size()*sizeof(uint32_t));
        const bool cageMode=wire && !allEdges && !mesh->cage.empty();
        const int lineBytes=int(mesh->lines.size()*sizeof(uint32_t));
        const int cageBytes=int(mesh->cage.size()*sizeof(uint32_t));
        if(upload) {
            const int vertexBytes=(n*2+guideCount)*sizeof(Vertex);

            vb.reset(rhi()->newBuffer(QRhiBuffer::Dynamic,QRhiBuffer::VertexBuffer,vertexBytes));
            ib.reset(rhi()->newBuffer(QRhiBuffer::Immutable,QRhiBuffer::IndexBuffer,indexOffset+lineBytes+cageBytes));
            if(!vb->create()||!ib->create()) qFatal("RHI mesh buffer");
            upd->uploadStaticBuffer(ib.get(),0,indexOffset,mesh->tris.data());
            upd->uploadStaticBuffer(ib.get(),indexOffset,lineBytes,mesh->lines.data());
            if(cageBytes) upd->uploadStaticBuffer(ib.get(),indexOffset+lineBytes,cageBytes,mesh->cage.data());
            upload=false;
        }
        auto sz=renderTarget()->pixelSize();
        auto v=mesh->positions;
        Spin spin(camera.yaw,camera.pitch);
        for(auto &p:v) p=spin(p,{0,0,-100});
        std::vector<Vertex> verts(wire?n*2+guideCount:n);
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
        if(wire) {
            for(int i=0;i<n;i++) {
                auto &w=verts[n+i]; w=verts[i]; w.wire=1; w.p.Z-=.00019f;
            }
            for(int j=0;j<guideCount;j++) {
                const int idx=j/2*3;
                auto &w=verts[n*2+j];
                w=verts[n+mesh->guides[idx+j%2]];
                w.x=float(mesh->guides[idx+2]);w.p.Z-=.00003f;
            }
        }
        upd->updateDynamicBuffer(vb.get(),0,verts.size()*sizeof(Vertex),verts.data());
        cb->beginPass(renderTarget(),QColor(0,0,0,0),{1,0},upd);
        QRhiCommandBuffer::VertexInput input(vb.get(),0);
        for(int i=0;i<(wire?2:1);i++) {
            cb->setGraphicsPipeline(i?line.get():fill.get());
            cb->setViewport({0,0,float(sz.width()),float(sz.height())}); cb->setShaderResources();
            input.second=i?quint32(n*sizeof(Vertex)):0;
            cb->setVertexInput(0,1,&input,ib.get(),i?indexOffset+(cageMode?lineBytes:0):0,QRhiCommandBuffer::IndexUInt32);
            cb->drawIndexed(i?(cageMode?mesh->cage.size():mesh->lines.size()):mesh->tris.size());
        }
        if(wire && !cageMode && guideCount) {
            input.second=quint32(2*n*sizeof(Vertex));
            cb->setVertexInput(0,1,&input);
            cb->draw(guideCount);
        }
        cb->endPass();
    }
};

QQuickRhiItemRenderer *LiveView::createRenderer(){return new LiveRenderer;}
