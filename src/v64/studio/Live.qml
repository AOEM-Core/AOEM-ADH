import QtQuick
import QtQuick.Window
import AOEM.ASR 1.0
Window {
 id: root
 visible:true; width:Math.min(1440,Screen.desktopAvailableWidth-60);height:Math.min(920,Screen.desktopAvailableHeight-100)
 minimumWidth:930;minimumHeight:620
 property bool base:false
 property bool day:false
 property bool frozen:false
 property string status:"WAIT"
 title:"ASR Studio   /   Live 14.64   ·   "+status
 color:"#17181e"
 Session {id:session}
 function refresh(){if(!frozen)status=view.reload(base)}
 function angle(yaw){session.returnView([yaw,0,2.2,-100*Math.sin(yaw*Math.PI/180),0])}
 Component.onCompleted:{if(!session.open(assetRoot)){status="NO ASSET";return};angle(88.3);refresh()}
 Timer{interval:250;running:session.ready;repeat:true;onTriggered:root.refresh()}
 Rectangle{
  anchors.fill:parent;anchors.topMargin:60;anchors.bottomMargin:44
  gradient:Gradient{GradientStop{position:0;color:day?"#e1e4ed":"#404450"} GradientStop{position:1;color:day?"#bbc1cf":"#22232b"}}
  clip:true
  HeadView{id:view;anchors.fill:parent;model:session;revision:session.revision;sampleCount:4;clayLight:true;visible:session.ready&&status!=="WAIT"&&status!=="INVALID"}
  MouseArea{
   anchors.fill:parent;acceptedButtons:Qt.LeftButton|Qt.MiddleButton|Qt.RightButton
   property point last
   onPressed:m=>last=Qt.point(m.x,m.y)
   onPositionChanged:m=>{
    let dx=m.x-last.x,dy=m.y-last.y
    last=Qt.point(m.x,m.y)
    let k=Math.min(width/340,height/410)*session.zoom()
    if(m.buttons&Qt.LeftButton)session.look(dx,dy,0)
    else if(m.buttons)session.look(dx/k,dy/k,1)
   }
   onWheel:w=>session.look(Math.pow(1.12,w.angleDelta.y/120),0,2)
  }
 }
 Text{x:18;y:18;color:"#f6f7ff";font.pixelSize:19;font.bold:true;text:"ASR Studio    /    LIVE"}
 Row{anchors.right:parent.right;anchors.rightMargin:16;y:12;spacing:6
  Repeater{model:[base?"返回实时":"原版对照",frozen?"继续更新":"暂停更新","正面","斜面","正侧","标注角度","布线","光照","背景"]
   Rectangle{required property int index;required property string modelData
    width:caption.width+24;height:36;radius:8;color:mouse.containsMouse?"#485069":"#2b2e39"
    Text{id:caption;anchors.centerIn:parent;text:modelData;color:"#ebefff";font.pixelSize:14}
    MouseArea{id:mouse;anchors.fill:parent;hoverEnabled:true;onClicked:{
      if(index===0){base=!base;frozen=false;refresh()}
      if(index===1){frozen=!frozen;refresh()}
      if(index>=2&&index<=5)angle([0,45,90,88.3][index-2])
      if(index===6)view.styleId=1-view.styleId
      if(index===7)view.clayLight=!view.clayLight
      if(index===8)day=!day
    }}
   }
  }
 }
 Text{x:18;anchors.bottom:parent.bottom;anchors.bottomMargin:12;color:"#c0ceff";font.pixelSize:14
  text:(base?"原版":frozen?"暂停":"本地实时")+"    /    "+status+"      ·      只读预览"}
 Text{anchors.right:parent.right;anchors.rightMargin:20;anchors.bottom:parent.bottom;anchors.bottomMargin:12;color:"#bbbfcf";font.pixelSize:14;text:"左键旋转     中键或右键平移     滚轮缩放"}
}
