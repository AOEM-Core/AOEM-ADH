#include "Panel.h"
#include <iostream>
int main(int argc,char** argv){
 QCoreApplication app(argc,argv);
 if(argc!=2)return 1;
 Panel p;
 if(!p.open(QUrl::fromLocalFile(QDir(argv[1]).absolutePath())))return 2;
 auto base=p.doc;
 QFile csv("drag.csv"),poses("poses.bin");
 if(!csv.open(QFile::WriteOnly|QFile::NewOnly)||!poses.open(QFile::WriteOnly|QFile::NewOnly))return 3;
 QTextStream out(&csv);
 out<<"yaw,id,steps,x,y,dx,dy,error,otherMax,otherId,recorded\n";
 auto point=[&](int i){return p.points(960,820,false)[i].toPointF();};
 int checks=0;
 for(int yaw:{0,45,-45,90}){
  p.look(yaw,0,3);
  auto start=p.points(960,820,false);
  for(int i=0;i<30;i++){
   if(!yaw&&i==25)continue;
   for(int n:{1,8})for(QPointF t:{QPointF(8,0),QPointF(-8,0),QPointF(0,8),QPointF(0,-8)}){
    p.pointDown(i,960,820);
    for(int k=0;k<n;k++)p.drag(i,t.x()/n,t.y()/n,2);
    bool ok=p.pointUp(960,820,false,false);
    auto end=p.points(960,820,false);
    auto delta=[&](int j){return end[j].toPointF()-start[j].toPointF();};
    auto d=delta(i);double max=0;int id=-1;
    for(int j=0;j<30;j++)if(i!=j&&QVector2D(delta(j)).length()>max){max=QVector2D(delta(j)).length();id=j;}
    out<<yaw<<","<<i<<","<<n<<","<<t.x()<<","<<t.y()<<","<<d.x()<<","<<d.y()<<","<<QVector2D(t-d).length()<<","<<max<<","<<id<<","<<ok<<"\n";
    if(ok){
     auto after=p.doc.a;p.undo();if(p.doc.a!=base.a)return 4;
     p.undo(true);if(p.doc.a!=after)return 5;
     p.restore(0);checks++;
    }
    if(p.doc.a!=base.a)return 6;
   }
  }
 }
 p.look(0,0,3);
 for(int j=0;j<24;j++){
  auto a=base.a;Rig::preset(a,j,false);
  if(poses.write((char*)a.data(),184*4)!=184*4)return 7;
 }
 for(int j=0;j<105;j++){p.mark();p.set(0,j/110.f);}
 std::cout<<"undo-redo="<<checks<<" history="<<p.cursor();
 p.undo();p.mark();p.set(0,0);
 std::cout<<" future="<<p.history().size()-p.cursor()-1;
 p.key(false);p.pointDown(6,960,820);p.drag(6,8,0,2);p.pointUp(960,820,false,false);
 auto before=point(6);auto saved=p.doc;
 QTemporaryDir tmp;if(!tmp.isValid())return 8;
 auto url=QUrl::fromLocalFile(tmp.filePath("round.ya14"));
 p.io(url,1);p.reset();p.io(url,0);
 if(saved.a!=p.doc.a||saved.frames!=p.doc.frames)return 9;
 p.seek(1);
 std::cout<<" save-load=ok mouth-drift-after-seek="<<QVector2D(point(6)-before).length()<<"\n";
 return 0;
}
