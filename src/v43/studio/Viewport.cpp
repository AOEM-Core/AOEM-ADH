#include "Panel.h"
#include <rhi/qrhi.h>
// Orthographic light-space depth on the live geometry. No image inputs.
static void softKey(const EditorRig& rig,const std::vector<V>& p,std::vector<Vertex>& out){
 constexpr int side=640;
 constexpr float scale=1.35f;
 std::vector<float> depth(side*side,-1.e6f);
 auto unit=[](V n){return n*(1.f/sqrtf(std::max(dot3(n,n),1e-14f)));};
 V light=unit({-.32f,.82f,1.f});
 V right=unit(V{0,1,0}.cross(light)),up=light.cross(right);
 auto project=[&](V v){return V{320+scale*dot3(v,right),320+scale*dot3(v,up),dot3(v,light)};};
 std::vector<V> verts;verts.reserve(p.size());
 for(auto v:p)verts.push_back(project(v));
 const auto& f=rig.tris;
 for(size_t t=0;t<f.size();t+=3){
  V a=verts[f[t]],b=verts[f[t+1]],c=verts[f[t+2]];
  auto u=b-a,v=c-a;float det=u.X*v.Y-u.Y*v.X;
  if(det<.0001f)continue;
  int x0=std::max(0,int(ceilf(std::min({a.X,b.X,c.X})))),x1=std::min(side-1,int(std::max({a.X,b.X,c.X})));
  int y0=std::max(0,int(ceilf(std::min({a.Y,b.Y,c.Y})))),y1=std::min(side-1,int(std::max({a.Y,b.Y,c.Y})));
  for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
   float s=(x-a.X)*v.Y-(y-a.Y)*v.X,r=(y-a.Y)*u.X-(x-a.X)*u.Y;
   if(s<0||r<0||s+r>det)continue;
   float& z=depth[y*side+x];z=std::max(z,a.Z+(s*u.Z+r*v.Z)/det);
  }
 }
 std::vector<float> shadow(p.size());
 for(int i=0;i<p.size();i++){
  V n=unit(out[i].n);
  V a=project(p[i]+n*1.2f);
  int x=int(a.X+.5f),y=int(a.Y+.5f);
  if(x<2||y<2||x+2>=side||y+2>=side)continue;
  float blocked=0;
  for(int j=-2;j<=2;j++)for(int k=-2;k<=2;k++){
   float d=depth[(y+j)*side+x+k]-a.Z;
   blocked+=std::clamp((d-.65f)/3.f,0.f,1.f);
  }
  shadow[i]=blocked*.025f*std::clamp(.23f+dot3(n,light),.15f,1.f);
 }
 for(int i=0;i<p.size();i++){
  float s=0;for(int j:rig.edges[i])s+=shadow[j];
  out[i].wire=(1+out[i].wire)*(1-.66f*shadow[i]-.34f*s/std::max(1,int(rig.edges[i].size())))-1;
 }
}
// Discrete diffuse visibility from opposing patches of the current surface.
// Gather geodesic neighbours once, evaluate form factors on the current pose.
class Cavity{
 std::vector<int> start,neighbours;
public:
 void apply(const EditorRig& rig,const std::vector<V>& p,std::vector<Vertex>& dst){
  if(start.empty()){
   std::vector<int> seen(p.size(),-1),queue;
   for(int i=0;i<p.size();i++){
    start.push_back(int(neighbours.size()));seen[i]=i;queue.clear();queue.push_back(i);
    int first=0;
    for(int depth=0;depth<4;depth++){
     int end=int(queue.size());
     for(;first<end;first++)for(int j:rig.edges[queue[first]])if(seen[j]!=i){
      seen[j]=i;queue.push_back(j);neighbours.push_back(j);
     }
    }
   }
   start.push_back(int(neighbours.size()));
  }
  std::vector<V> normals(p.size());std::vector<float> areas(p.size()),shade(p.size());
  for(int i=0;i<p.size();i++){
   V n=dst[i].n;float len=sqrtf(std::max(dot3(n,n),1e-14f));
   normals[i]=n*(1.f/len);areas[i]=len*.0397887f;
  }
  for(int i=0;i<p.size();i++){
   V a=p[i],n=normals[i];float blocked=0;
   for(int k=start[i];k<start[i+1];k++){
    int j=neighbours[k];V d=p[j]-a;float c=dot3(n,d);
    if(c<=0)continue;
    float b=-dot3(normals[j],d);if(b<=0)continue;
    float r=dot3(d,d)+.0025f;
    blocked+=c*b*areas[j]/(r*(r+areas[j])*(1+r/400.f));
   }
   shade[i]=std::min(.88f,1.42f*blocked);
  }
  for(int i=0;i<p.size();i++){
   float s=0;for(int j:rig.edges[i])s+=shade[j];
   dst[i].wire=-.65f*shade[i]-.35f*s/std::max(1,int(rig.edges[i].size()));
  }
 }
};
class Renderer:public QQuickRhiItemRenderer{
 std::shared_ptr<EditorRig> rig;Camera camera;Shape offsets;bool guard=false;Pose a{};int style=0;
 std::unique_ptr<QRhiBuffer> vb,ib;std::unique_ptr<QRhiShaderResourceBindings> bindings;
 std::unique_ptr<QRhiGraphicsPipeline> fill,line;
 Cavity cavity;bool lighting=true;bool ambient=!qEnvironmentVariableIsSet("ASR_FLAT_LIGHT");
 bool upload=true;
 void synchronize(QQuickRhiItem* q)override{
  auto item=static_cast<Viewport*>(q);if(!item->panel)return;
  lighting=item->clayLight;auto m=item->panel;rig=m->rig;camera=m->cam;offsets=m->currentOffsets();guard=m->guarded();a=m->current();style=item->style;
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
  if(ambient&&lighting&&style==0&&sz.width()>350){cavity.apply(*rig,v,verts);softKey(*rig,v,verts);}
  upd->updateDynamicBuffer(vb.get(),0,verts.size()*sizeof(Vertex),verts.data());
  if(style==1){for(auto& p:verts){p.wire=1;p.x=0;p.p.Z-=.00029f;}
   // Tint a one-edge neighborhood of verified landmark vertices on the quad cage.
   for(const auto& a:rig->anchors){
    int i=a["packed"].toInt(-1);if(i<0||i>=int(verts.size())||!a["editable"].toBool())continue;
    auto group=a["group"].toString();
    int k=group=="eyes"?1:group=="nose"?2:group=="lips"?3:0;
    if(!k)continue;
    verts[i].x=k;
    for(int j:rig->edges[i])verts[j].x=k;
   }
   upd->updateDynamicBuffer(vb.get(),verts.size()*sizeof(Vertex),verts.size()*sizeof(Vertex),verts.data());}
  cb->beginPass(renderTarget(),QColor(0,0,0,0),{1,0},upd);
  QRhiCommandBuffer::VertexInput input(vb.get(),0);
  for(int i=0;i<(style==1?2:1);i++){
   cb->setGraphicsPipeline(i?line.get():fill.get());cb->setViewport({0,0,float(sz.width()),float(sz.height())});cb->setShaderResources();
   input.second=i?quint32(verts.size()*sizeof(Vertex)):0;cb->setVertexInput(0,1,&input,ib.get(),i?24*Rig::M:0,QRhiCommandBuffer::IndexUInt32);cb->drawIndexed((i?8:6)*Rig::M);}
  cb->endPass();}
};
QQuickRhiItemRenderer* Viewport::createRenderer(){return new Renderer;}
