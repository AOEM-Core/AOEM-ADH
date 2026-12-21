#include "Panel.h"
#include <rhi/qrhi.h>
class Renderer:public QQuickRhiItemRenderer{
 std::shared_ptr<EditorRig> rig;Camera camera;Shape offsets;bool guard=false;Pose a{};int style=0;
 std::unique_ptr<QRhiBuffer> vb,ib;std::unique_ptr<QRhiShaderResourceBindings> bindings;
 std::unique_ptr<QRhiGraphicsPipeline> fill,line;
 bool upload=true;
 void synchronize(QQuickRhiItem* q)override{
  auto item=static_cast<Viewport*>(q);if(!item->panel)return;
  auto m=item->panel;rig=m->rig;camera=m->cam;offsets=m->currentOffsets();guard=m->guarded();a=m->current();style=item->style;
  if(item->preset>=0&&item->preset<24){camera={0,0,1.14f,0,41};a[156]=a[157]=a[158]=0;Rig::preset(a,item->preset,item->transfer);}
 }
 void initialize(QRhiCommandBuffer*)override{
  if(fill&&fill->rhi()==rhi())return;
  vb.reset(rhi()->newBuffer(QRhiBuffer::Dynamic,QRhiBuffer::VertexBuffer,sizeof(Vertex)*Rig::N*2));
  ib.reset(rhi()->newBuffer(QRhiBuffer::Immutable,QRhiBuffer::IndexBuffer,14*Rig::M*4));upload=true;
  bindings.reset(rhi()->newShaderResourceBindings());if(!vb->create()||!ib->create()||!bindings->create())qFatal("RHI buffers");
  QRhiVertexInputLayout layout;layout.setBindings({{sizeof(Vertex)}});using At=QRhiVertexInputAttribute;
  layout.setAttributes({{0,0,At::Float3,0},{0,1,At::Float3,12},{0,2,At::Float4,24}});
  auto vs=QShader::fromSerialized(EditorRig::file(":/asr/skin.vert.qsb"));
  auto fs=QShader::fromSerialized(EditorRig::file(":/asr/skin.frag.qsb"));
  for(auto ptr:{&fill,&line}){
   ptr->reset(rhi()->newGraphicsPipeline());auto p=ptr->get();p->setShaderStages({{QRhiShaderStage::Vertex,vs},{QRhiShaderStage::Fragment,fs}});
   p->setVertexInputLayout(layout);p->setShaderResourceBindings(bindings.get());p->setRenderPassDescriptor(renderTarget()->renderPassDescriptor());
   p->setSampleCount(renderTarget()->sampleCount());p->setDepthTest(true);p->setDepthWrite(true);p->setDepthOp(QRhiGraphicsPipeline::LessOrEqual);
   if(ptr==&line)p->setTopology(QRhiGraphicsPipeline::Lines);
   if(!p->create())qFatal("pipeline creation");}
 }
 void render(QRhiCommandBuffer* cb)override{
  if(!rig||!fill)return;auto upd=rhi()->nextResourceUpdateBatch();
  if(upload){upd->uploadStaticBuffer(ib.get(),0,24*Rig::M,rig->tris.data());upd->uploadStaticBuffer(ib.get(),24*Rig::M,32*Rig::M,rig->lines.data());upload=false;}
  auto sz=renderTarget()->pixelSize();auto v=rig->surface(a,offsets,camera,nullptr,guard);
  std::vector<Vertex> verts(v.size());auto& q=rig->quads;
  for(int i=0;i<q.size();i+=4){V n=(v[q[i+2]]-v[q[i]]).cross(v[q[i+3]]-v[q[i+1]]);for(int j=0;j<4;j++)verts[q[i+j]].n+=n;}
  float scale=qMin(sz.width()/340.f,sz.height()/410.f)*camera.zoom;
  float sx=scale*2/sz.width(),sy=scale*(rhi()->isYUpInNDC()?2:-2)/sz.height();
  for(int i=0;i<v.size();i++){auto& w=verts[i];auto x=v[i];w.p={(x.X+camera.dx)*sx,(x.Y+camera.dy)*sy,.5f-x.Z/1600};w.x=x.X;w.cut=style==2;w.wire=0;w.alpha=style==3?.42f:1.f;}
  upd->updateDynamicBuffer(vb.get(),0,verts.size()*sizeof(Vertex),verts.data());
  if(style==1){for(auto& p:verts){p.wire=1;p.p.Z-=.00029f;}upd->updateDynamicBuffer(vb.get(),verts.size()*sizeof(Vertex),verts.size()*sizeof(Vertex),verts.data());}
  cb->beginPass(renderTarget(),QColor(0,0,0,0),{1,0},upd);
  QRhiCommandBuffer::VertexInput input(vb.get(),0);
  for(int i=0;i<(style==1?2:1);i++){
   cb->setGraphicsPipeline(i?line.get():fill.get());cb->setViewport({0,0,float(sz.width()),float(sz.height())});cb->setShaderResources();
   input.second=i?quint32(verts.size()*sizeof(Vertex)):0;cb->setVertexInput(0,1,&input,ib.get(),i?24*Rig::M:0,QRhiCommandBuffer::IndexUInt32);cb->drawIndexed((i?8:6)*Rig::M);}
  cb->endPass();}
};
QQuickRhiItemRenderer* Viewport::createRenderer(){return new Renderer;}
