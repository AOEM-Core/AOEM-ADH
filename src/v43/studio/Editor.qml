import QtQuick
import QtQuick.Controls.Basic
import QtQuick.Dialogs
import AOEM.ASR 1.0
Item {
 id: root;objectName:"asrEditor"
 required property url assetDirectory
 property color accent: "#d2dfff"
 property color surface: "#1c1d23"
 property color borderColor: "#393b45"
 property int mode: 0
 property int tab: 0
 property int page: 0
 property int selected: 0
 property bool day: false
 property bool review:false
 property bool wireReview:false
 Shortcut{sequence:"W";enabled:review;onActivated:wireReview=!wireReview}
 property bool cameraLock:false
 property var homeCamera:[]
 property bool exploring:homeCamera.length===5
 property var angles:[[0,0],[180,0],[-90,0],[90,0],[0,90],[0,-90],[-32,0]]
 property var viewNames:cn?["正面","背面","左侧","右侧","俯视","仰视","左斜面"]:["Front","Back","Left","Right","Top","Bottom","Three-quarter"]
 function inspectCamera(){if(cameraLock&&!exploring)homeCamera=session.cameraState()}
 function returnCamera(){if(exploring){session.returnView(homeCamera);homeCamera=[]}}
 function cameraStep(x,y,op){inspectCamera();session.look(x,y,op)}
 function presetView(i){
  if(i<0||i>=angles.length)return
  if(cameraLock||review){cameraStep(angles[i][0],angles[i][1],3);return}
  let keys=["07_02","07_05","07_04","07_06","","","07_01"]
  if(overlay&&photo&&photo.key!=="+"&&keys[i]){
   let j=pictures.findIndex(p=>p.key===keys[i])
   if(j>=0){choosePhoto(j);return}
  }
  session.look(angles[i][0],angles[i][1],3)
 }
 Instantiator{model:6;delegate:Shortcut{required property int index;sequence:"Ctrl+"+(index+1);onActivated:presetView(index)}}
 Shortcut{sequence:"Ctrl+0";onActivated:returnCamera()}
 component CameraInput:MouseArea{
  property bool clay:false
  property bool rotate:false
  property point previous
  acceptedButtons:Qt.LeftButton|Qt.MiddleButton|Qt.RightButton
  preventStealing:true
  anchors.fill:parent;z:999
  onPressed:e=>{
   rotate=e.button===Qt.LeftButton
   if(!clay&&e.button!==Qt.MiddleButton&&!(rotate&&(e.modifiers&Qt.AltModifier))){e.accepted=false;return}
   previous=Qt.point(e.x,e.y);inspectCamera()
  }
  onPositionChanged:e=>{
   if(!pressed)return
   let k=rotate?1:Math.min(width/340,height/410)*session.zoom()
   cameraStep((e.x-previous.x)/k,(e.y-previous.y)/k,rotate?0:1)
   previous=Qt.point(e.x,e.y)
  }
  onWheel:e=>{if(!clay&&adjustRef&&(e.modifiers&Qt.ShiftModifier))stepRef(Math.pow(1.12,e.angleDelta.y/120));else cameraStep(Math.pow(1.12,e.angleDelta.y/120),0,2);e.accepted=true}
  onDoubleClicked:if(clay)showClay()
 }
 function showClay(){
  play.stop()
  if(review)returnCamera()
  review=!review
 }
 Shortcut{sequence:"Shift+L";onActivated:{primary.clayLight=!primary.clayLight;notify(primary.clayLight?t("Clay · soft shadows","白模 · 柔影"):t("Clay · original light","白模 · 原光照"))}}
 Shortcut{sequence:"F";onActivated:showClay()}
 Shortcut{sequence:"Escape";enabled:review||exploring;onActivated:{if(review)showClay();else returnCamera()}}
 Loader{
  active:review;z:10000;anchors.fill:parent;focus:review
  sourceComponent:Component{
   Rectangle{
    color:"#34363e"
    HeadView{anchors.fill:parent;model:session;styleId:wireReview?1:0;revision:session.revision;sampleCount:4}
    CameraInput{clay:true}
   }
  }
 }
 property int previewRevision:0
 Timer{id:previewUpdate;interval:145;onTriggered:previewRevision++}
 property int traceMode:0
 Shortcut{sequence:"G";enabled:!!photo&&!!photo.guides&&!review&&!exploring;onActivated:{
  traceMode=(traceMode+1)%4
  notify([t("Guides off","辅助线关闭"),t("Reference + baseline","参考蓝线 + 原白模橙线"),t("Reference","参考蓝线"),t("Baseline","原白模橙线")][traceMode])
 }}
 property bool heat:false
 property bool nearHeat:false
 Shortcut{sequence:"H";enabled:mapError.visible;onActivated:nearHeat=!nearHeat}
 property bool fitAvailable:false
 property bool handles: true
 property int brush:0
 property var brushes:[t("Points","控制点"),t("Grab","抓取"),t("Inflate","膨胀"),t("Deflate","压低"),t("Smooth","平滑"),t("Erase","擦除")]
 property string group:"base"
 property bool fine:group!=="base"&&handles&&brush===0&&mode!==4&&!adjustRef
 property bool adding:false
 property bool boxing:false
 property bool normalEdit:false
 property var chosen:[]
 property bool curveMode:group.startsWith("line")
 property var lineNames:cn?["上眼睑","下眼睑","眼褶","上唇","下唇","上唇缝","下唇缝","鼻翼","下颌","耳廓"]:["Upper lid","Lower lid","Fold","Upper lip","Lower lip","Upper seam","Lower seam","Ala","Jawline","Helix"]
 property var lines:Array.from({length:20},(_,i)=>"line"+i)
 property var groups:["base","eyes","brows","nose","lips","cheeks","ears","jaw","skull","tongue","all","user"].concat(lines)
 property var groupNames:(cn?["基础 30","眼睑","眉毛","鼻部","嘴唇","面颊","耳部","下颌","头颅","舌头","GLR 全部","自定义"]:["Basic 30","Eyelids","Brows","Nose","Lips","Cheeks","Ears","Jaw","Skull","Tongue","All GLR","Custom"]).concat(lines.map((s,i)=>(i%2?"− ":"+ ")+lineNames[Math.floor(i/2)]))
 property var fineIds:[]
 function loadGroup(g){
  chosen=[];adding=false;boxing=false;group=g;brush=0;freeEdit=true
  fineIds=session.pointIds(g);if(g.startsWith("line"))chosen=fineIds.slice()
 }
 function finePin(id){let r=session.revision;return session.pinned(id)}
 function rebuildCustom(){if(group==="user"){let list=session.pointIds("user");if(list.join()!==fineIds.join()){fineIds=list;chosen=chosen.filter(s=>list.indexOf(s)>=0)}}}
 property bool freeEdit:true
 property bool mirrorEdit:false
 property bool depthEdit:false
 property real falloff:20
 function isPinned(i){let r=session.revision;return session.locked(i)}
 property bool migrated: false
 property string message: ""
 property var tags: [t("Rest","静息"),t("Blink","闭眼"),t("Smile","微笑"),t("Laugh","大笑"),t("Surprise","惊讶"),t("Frown","皱眉"),t("Left","左看"),t("Forward","前视"),t("Right","右看"),t("Up","上看"),t("Down","下看"),t("Closed","合眼"),"M","A","I","O","U","F",t("Listen","聆听"),t("Curious","疑问"),t("Focus","专注"),t("Shy","害羞"),t("Yawn","哈欠"),t("Turn","认出")]
 property var fields: [[t("Eye width","眼睛宽度"),t("Eye height","眼睛高度"),t("Outer corner height","外眼角高低"),t("Outer corner width","外眼角间距"),t("Eye depth","眼球深度"),t("Lid rim · proxy","睑缘厚度 · 近似"),t("Lip volume","嘴唇厚度"),t("Corner height","嘴角高低"),t("Mouth width","嘴角间距"),t("Jaw width","下颌宽度"),t("Chin length","下巴长度"),t("Chin projection","下巴前突"),t("Nose width","鼻翼宽度"),t("Nose height","鼻尖高度"),t("Tip projection","鼻尖前突"),t("Bridge depth","鼻梁深度"),t("Brow height","眉弓高度"),t("Brow spacing","眉间距"),t("Eye spacing","双眼间距"),t("Eye line","眼位高度"),t("Cheek width","面颊宽度"),t("Cheek volume","面颊饱满度"),t("Cheek height","面颊高度"),t("Ear span","耳间距"),t("Ear height","耳位高度"),t("Ear depth","耳位深度"),t("Mouth height","口部高度"),t("Mouth projection","口部前突"),t("Cupid’s bow","唇峰高度"),t("Chin width","下巴宽度"),t("Temple width","太阳穴宽度"),t("Crown height","头顶高度"),t("Forehead depth","前额深度"),t("Back of head","后脑深度"),t("Jaw angle height","下颌角高度"),t("Inner eye corners","内眼角间距"),general?t("Head width","头宽"):t("V09B fit","V09B 修形")],[t("Left eye · horizontal","左眼水平"),t("Left eye · vertical","左眼垂直"),t("Right eye · horizontal","右眼水平"),t("Right eye · vertical","右眼垂直"),t("Head yaw","头部转向"),t("Pitch","俯仰"),t("Roll","侧倾")],tags.slice(1),session.channels,session.keys]
 property var starts:[0,152,12,35,103]
 Session { id:session }
 Component.onCompleted: {
 if(!session.open(assetDirectory)){message=t("Failed to load mesh","无法加载模型");return}
 fitAvailable=session.hasFit();general=session.generic();catalog=general?[]:session.photos()
 if(catalog.length)choosePhoto(0,false)
 }
 function begin(label){play.stop();session.checkpoint(label||"Edit");selected=-1}
 function openFile(op){play.stop();dialog.op=op;dialog.open()}
 function activate(i){play.stop();session.preset(i,migrated);selected=i;finish()}
 function jump(t){play.stop();selected=-1;session.seek(t)}
 FileDialog {
  id:dialog; property int op:0
  currentFolder: session.folder
  fileMode: op===0?FileDialog.OpenFile:FileDialog.SaveFile
  defaultSuffix: op===2?"obj":op===1?"ya14":op===0?"":"asrp"
  nameFilters: op===2?["Wavefront (*.obj)"]:op===0?["ASR (*.asrp *.ya14)"]:op===1?["Character (*.ya14)"]:[t("Local project","本地工程")+" (*.asrp)"]
  onAccepted:{if(op===0)selected=-1;message=ioMessage(session.io(selectedFile,op));notice.restart()}
 }
 Timer{id:recovery;interval:3000;onTriggered:{
  if(play.running){restart();return}
  if(!session.backup()){message=t("Recovery pending · save manually","恢复文件待写入，请手动保存");notice.restart();interval=10000;restart()}else interval=3000
 }}
 Timer{id:notice;interval:4200;onTriggered:message=""}
 Timer{id:play;interval:12;repeat:true;property double origin
  onTriggered:{let f=Math.floor((Date.now()-origin)*.03);if(!looping&&f>=420){play.stop();session.seek(420);return}if(f%421!==session.frame)session.seek(f%421)}
 }
 function playback(){if(play.running){play.stop();return}if(session.stamps.length<2){message=t("Set keys at two different times","请在两个不同时间点设置关键帧");notice.restart();return}if(session.frame===420)session.seek(0);selected=-1;play.origin=Date.now()-session.frame/0.03;play.start()}
 Shortcut{sequence:"Ctrl+Z";onActivated:{play.stop();selected=-1;session.undo(false)}}
 Shortcut{sequence:"Ctrl+Y";onActivated:{play.stop();selected=-1;session.undo(true)}}
 Shortcut{sequence:"Ctrl+S";onActivated:openFile(3)}
 Shortcut{sequence:"Ctrl+Shift+S";onActivated:openFile(1)}
 Shortcut{sequence:"K";onActivated:{play.stop();session.key(false)}}
 component Txt:Text {font.family:cn?"Microsoft YaHei UI":"Segoe UI";font.letterSpacing:cn ? .25 : 0;font.pixelSize:14;color:"#e7e8ee";verticalAlignment:Text.AlignVCenter}
 component Key:Rectangle{
  id:key;property string title;property bool active:false;property bool plain:false;property int size:14;signal hit()
  width:caption.implicitWidth+26;height:34;radius:7
  color:active?root.accent:(touch.containsMouse?"#363941":plain?"transparent":"#272931")
  border.width:active||plain?0:1;border.color:root.borderColor
  Txt{id:caption;anchors.centerIn:parent;text:key.title;font.pixelSize:key.size;color:key.active?"#151925":"#e6e6ec";font.weight:key.active?600:500}
  MouseArea{id:touch;anchors.fill:parent;hoverEnabled:true;cursorShape:Qt.PointingHandCursor;onClicked:key.hit()}
 }
 Rectangle{anchors.fill:parent;color:"#15161b"}
 Rectangle{
  id:top;width:parent.width;height:60;color:"#17181d"
  Txt{visible:!session.branded();x:22;height:60;text:"◈";font.pixelSize:30;color:accent}
  Image{source:session.branded()?"AOEM.png":"";x:18;y:12;width:39;height:35;fillMode:Image.PreserveAspectFit;mipmap:true}
  Txt{x:67;height:60;text:"AOEM";font.bold:true;font.pixelSize:22}
  Rectangle{x:154;y:18;width:1;height:24;color:"#42444b"}
  Txt{x:174;height:60;text:"ASR Studio";font.pixelSize:17;color:"#c6c8d1"}
  Rectangle{anchors.centerIn:parent;radius:10;color:"#101116";width:modeRow.width+10;height:44;border.color:"#303139"
   Row{id:modeRow;anchors.centerIn:parent;spacing:2
    Repeater{model:[t("Clay","白模"),t("Wire","布线"),t("Slice","剖面"),t("Glass","透明"),t("Rig","关节")]
     Key{required property int index;required property string modelData;title:modelData;width:72;plain:mode!==index;color:mode===index?"#353740":"transparent";onHit:mode=index}
    }
   }
  }
  Row{anchors.right:parent.right;anchors.rightMargin:17;y:13;spacing:7
   Key{title:cn?"EN":"中文";objectName:"language";width:54;onHit:cn=!cn}
   Key{title:"↶";size:21;plain:true;onHit:{play.stop();session.undo(false)}}
   Key{title:"↷";size:21;plain:true;onHit:{play.stop();session.undo(true)}}
   Key{title:t("Open","载入");onHit:openFile(0)}
   Key{title:t("Save","保存");onHit:openFile(3);ToolTip.visible:saveHover.hovered;ToolTip.text:t("Local project · Ctrl+Shift+S for character only","本地工程 · Ctrl+Shift+S 单独保存角色");HoverHandler{id:saveHover}}
   Key{title:t("↓  Export","↓   导出 OBJ");active:true;onHit:openFile(2)}
  }
 }
 Rectangle{
  id:rail;anchors.top:top.bottom;anchors.right:parent.right;anchors.bottom:parent.bottom;width:358;color:root.surface
  Txt{x:14;y:17;text:t("Poses","表情");font.pixelSize:19;font.bold:true}
  Key{x:84;y:15;width:94;visible:!general;title:migrated?t("Transfer ⇄","迁移试验 ⇄"):"GNM ⇄";active:migrated;height:30;size:13;onHit:{migrated=!migrated;tab=migrated?4:0;selected=-1}}
  Row{y:14;anchors.right:parent.right;anchors.rightMargin:13;spacing:2
   Key{title:"‹";width:26;plain:true;size:20;onHit:page=1-page}
   Txt{text:(page+1)+" / 2";height:34;font.pixelSize:12;color:"#a7acba"}
   Key{title:"›";width:26;plain:true;size:20;onHit:page=1-page}
   Key{title:t("↺  Reset","↺  重置");plain:true;size:13;onHit:{page=0;activate(0)}}
  }
  Grid{x:18;y:59;columns:4;spacing:6
   Repeater{model:12
    Rectangle{
     id:card;objectName:"pose"+index;required property int index;property int pose:page*12+index
     width:76;height:84;radius:9;color:"#363944";clip:true
     HeadView{anchors.fill:parent;anchors.margins:2;model:session;preview:card.pose;transfer:migrated;revision:previewRevision}
     Rectangle{anchors.fill:parent;radius:9;gradient:Gradient{GradientStop{position:.55;color:"transparent"}GradientStop{position:1;color:"#e4090b11"}}}
     Txt{anchors.horizontalCenter:parent.horizontalCenter;anchors.bottom:parent.bottom;anchors.bottomMargin:4;text:tags[card.pose];font.pixelSize:13;font.bold:true}
     Rectangle{anchors.fill:parent;color:"transparent";border.width:selected===card.pose?2:1;border.color:selected===card.pose||choose.containsMouse?accent:"#464853";radius:9}
     MouseArea{id:choose;anchors.fill:parent;hoverEnabled:true;cursorShape:Qt.PointingHandCursor;onClicked:activate(card.pose)}
    }
   }
  }
  Rectangle{y:341;width:parent.width;height:1;color:"#34353d"}
  Row{x:15;y:351;spacing:2
   Repeater{model:[t("Face","面部"),t("Gaze","视线"),t("Mix","混合"),"OpenXR",t("Keys",general?"形态键":"迁移键")]
    Item{required property int index;required property string modelData;width:64;height:40
     Txt{anchors.centerIn:parent;text:modelData;font.pixelSize:13;font.bold:index===tab;color:index===tab?"white":"#adb2c1"}
     Rectangle{width:35;height:2;anchors.bottom:parent.bottom;anchors.horizontalCenter:parent.horizontalCenter;color:accent;visible:index===tab}
     MouseArea{anchors.fill:parent;cursorShape:Qt.PointingHandCursor;onClicked:{tab=index;params.positionViewAtBeginning()}}
    }
   }
  }
  ListView{
   id:params;x:18;y:408;width:334;height:parent.height-y-62;clip:true
   model:fields[tab];spacing:4;ScrollBar.vertical:ScrollBar{policy:ScrollBar.AsNeeded}
   header:Rectangle{
    visible:tab===1;height:tab===1?165:0;width:318;color:"#14151a";radius:9;border.color:borderColor
    Rectangle{height:1;width:parent.width-58;x:29;y:82;color:"#35363e"}
    Rectangle{width:1;height:107;y:29;x:159;color:"#35363e"}
    Repeater{model:[t("U","上"),t("D","下"),t("L","左"),t("R","右")];Txt{required property int index;required property string modelData;text:modelData;font.pixelSize:11;color:"#a2a5b3";x:[153,153,9,295][index];y:[6,140,74,74][index]}}
    Repeater{model:2;Rectangle{required property int index;width:13;height:13;radius:7;color:index===0?accent:"white"
     x:152+145*root.value(152+index*2);y:76-70*root.value(153+index*2)}}
    MouseArea{anchors.fill:parent;preventStealing:true;onReleased:finish();onPressed:e=>{begin("Gaze");aim(e)};onPositionChanged:e=>{if(pressed)aim(e)}
     function aim(e){for(let i of [152,154]){session.set(i,(e.x-159)/145);session.set(i+1,(82-e.y)/70)}}}
   }
   delegate:Item{
    id:field;required property int index;required property string modelData
    property int channel:tab===0&&index>=12?147+index:starts[tab]+index
    property real amount:root.value(channel)
    width:315;height:53
    Txt{text:field.modelData;y:4;font.pixelSize:13;MouseArea{anchors.fill:parent;onDoubleClicked:{begin();session.set(field.channel,0)}}}
    Rectangle{width:56;height:23;radius:5;color:"#2a2d36";anchors.right:parent.right
     Txt{anchors.centerIn:parent;text:tab===1?Math.round(field.amount*[30,22,30,22,60,38,30][field.index])+"°":Math.round(field.amount*100)+"%";color:accent;font.pixelSize:12}}
    Slider{
     id:slide;objectName:"slider"+field.index;y:24;width:parent.width;height:27;from:tab<=1&&(field.channel!==183||general)?-1:0;to:1;value:field.amount
     onPressedChanged:{if(pressed)begin(tab===0?"#"+field.index:"Edit");else if(tab!==0)finish()}
     onMoved:session.set(field.channel,value)
     background:Rectangle{x:7;y:13;width:slide.width-14;height:3;color:"#42444e";radius:2
      Rectangle{height:3;color:accent;x:Math.min(slide.visualPosition,slide.from<0 ? 0.5 : 0)*parent.width;width:Math.abs(slide.visualPosition-(slide.from<0 ? 0.5 : 0))*parent.width}}
     handle:Rectangle{width:12;height:12;radius:6;x:slide.visualPosition*(slide.width-width);y:8;color:slide.pressed?accent:"white"}
    }
   }
  }
  Rectangle{anchors.bottom:parent.bottom;width:parent.width;height:55;color:"#18191e"
   Key{x:14;y:10;title:t("Reset all","重置全部");size:12;onHit:{play.stop();session.reset();selected=0}}
   Txt{anchors.right:parent.right;anchors.rightMargin:18;height:55;color:accent;font.pixelSize:12;text:primary.effectiveColorBufferSize.width+" × "+primary.effectiveColorBufferSize.height+"    ·    "+root.rate}
  }
 }
 function value(i){let r=session.revision;return i>=0&&i<184?session.get(i):0}
 property string rate:"Vulkan"
 property int swaps:0
 Connections{target:root.Window.window
  function onFrameSwapped(){root.swaps++}
 }
 Timer{interval:1000;running:true;repeat:true;onTriggered:{rate=swaps>4?swaps+" FPS":"Vulkan";swaps=0}}
 Item {
  CameraInput{}
  id:stage;anchors.left:leftRail.right;anchors.top:top.bottom;anchors.right:rail.left;anchors.bottom:timeline.top;clip:true
  Canvas{
   id:bg;anchors.fill:parent;property bool light:day;onLightChanged:requestPaint();onWidthChanged:requestPaint();onHeightChanged:requestPaint()
   onPaint:{let g=getContext("2d");let b=g.createRadialGradient(width*.5,height*.45,0,width*.5,height*.45,Math.max(width,height)*.68);b.addColorStop(0,day?"#fcfdff":"#454952");b.addColorStop(1,day?"#a6b6c8":"#15161c");g.fillStyle=b;g.fillRect(0,0,width,height)}
  }
  HeadView{id:primary;objectName:"primary";anchors.fill:parent;model:session;styleId:mode;revision:session.revision;sampleCount:4}
  property real viewAngle:{let r=session.revision;return session.angle()}
  Image{
   id:guide;objectName:"guide";visible:overlay&&!exploring&&!!photo;opacity:opacityRef;source:photo?photo.url:"";autoTransform:true;asynchronous:false;mipmap:true
   property point pan:{let r=session.revision;return session.pan()}
   property real mult:photo?stage.scalePx*90/Math.max(1,photo.span)*magnify:1
   width:photo?photo.w*mult:0;height:photo?photo.h*mult:0
   x:photo?stage.width/2+(pan.x+shiftX+100*Math.sin(stage.viewAngle*Math.PI/180))*stage.scalePx-photo.cx*mult:0
   y:photo?stage.height/2+(shiftY-pan.y)*stage.scalePx-photo.cy*mult:0
   transform:Rotation{origin.x:photo?photo.cx*guide.mult:0;origin.y:photo?photo.cy*guide.mult:0;angle:twist}
   onStatusChanged:if(status===Image.Error)notify(t("Image unavailable","图片无法读取"))
  }
  Rectangle{
   visible:traces.seamActive&&!review
   anchors.horizontalCenter:parent.horizontalCenter;anchors.bottom:parent.bottom;anchors.bottomMargin:54
   width:320;height:36;radius:10;color:"#dd20212a";z:80
   Row{
    anchors.centerIn:parent;spacing:6
    Text{text:t("Corners","嘴角斜率");color:"white";anchors.verticalCenter:parent.verticalCenter}
    Slider{
     id:cornerDial;width:174;from:-.15;to:.15
     value:{let r=session.revision;return session.lipSlope()}
     onPressedChanged:if(pressed)begin(t("Lip corners","嘴角斜率"))
     onMoved:session.setLipSlope(value)
    }
    Text{width:46;text:cornerDial.value.toFixed(3);color:"#c3c8ff";anchors.verticalCenter:parent.verticalCenter}
   }
  }
  Canvas{
   id:traces;objectName:"drawingGuides";anchors.fill:parent;z:1
   property real tilt:{let r=session.revision;return session.elevation()}
   property bool aligned:!exploring&&!!photo&&!!photo.guides&&Math.abs(stage.viewAngle-photo.yaw)<.1&&Math.abs(tilt)<.1
   property bool seamActive:traceMode===1&&!!photo&&photo.key==="03_04"&&Math.abs(Math.atan2(Math.sin(stage.viewAngle*Math.PI/180),Math.cos(stage.viewAngle*Math.PI/180)))<=.96&&Math.abs(tilt)<=30
   visible:traceMode>0&&(aligned||seamActive)
   property string key:[seamActive?session.revision:0,traceMode,refIndex,width,height,guide.x,guide.y,guide.mult,twist].join("/")
   onKeyChanged:if(visible)requestPaint()
   onVisibleChanged:if(visible)requestPaint()
   onPaint:{
    let g=getContext("2d");g.reset();g.clearRect(0,0,width,height)
    if(!visible)return
    g.save();g.translate(guide.x+photo.cx*guide.mult,guide.y+photo.cy*guide.mult)
    g.rotate(twist*Math.PI/180);g.scale(guide.mult,guide.mult);g.translate(-photo.cx,-photo.cy)
    g.lineJoin="round";g.lineCap="round"
    function stroke(rows,color){
     g.beginPath()
     for(let a of rows){
      if(a[0]==="M")g.moveTo(a[1],a[2])
      if(a[0]==="L")g.lineTo(a[1],a[2])
      if(a[0]==="Q")g.quadraticCurveTo(a[1],a[2],a[3],a[4])
      if(a[0]==="C")g.bezierCurveTo(a[1],a[2],a[3],a[4],a[5],a[6])
     }
     g.lineWidth=3.2/guide.mult;g.strokeStyle="#69202632";g.stroke()
     g.lineWidth=1.65/guide.mult;g.strokeStyle=color;g.stroke()
    }
    if(aligned)for(let line of photo.guides){
     if(traceMode!==2)stroke(line.baseline,"#ff9f55")
     if(traceMode!==3)stroke(line.reference,"#429aff")
    }
    g.restore()
    if(seamActive){
     let points=session.lipSection(width,height)
     g.lineWidth=2.2;g.lineCap="round"
     for(let i=1;i<points.length;i++){
      let a=points[i-1],b=points[i]
      if(Math.abs(Math.sin(stage.viewAngle*Math.PI/180))>.25&&a.station*Math.sin(stage.viewAngle*Math.PI/180)>0)continue
      if(!a.valid||!b.valid||a.gap>2||b.gap>2)continue
      g.beginPath();g.moveTo(a.x,a.y);g.lineTo(b.x,b.y)
      g.strokeStyle=Math.min(a.gap,b.gap)<0?"#ff375a":"#9954ff";g.stroke()
     }
    }
   }
  }
  property real scalePx:{let r=session.revision;return Math.min(width/340,height/410)*session.zoom()}
  MouseArea{
   anchors.fill:parent;acceptedButtons:Qt.LeftButton|Qt.RightButton|Qt.MiddleButton
   property point prev
   onPressed:e=>{selectedPoint=-1;prev=Qt.point(e.x,e.y);if(adjustRef&&!exploring)session.checkpoint("Align")}
   onPositionChanged:e=>{if(!pressed)return;if(adjustRef&&!exploring){shiftX+=(e.x-prev.x)/stage.scalePx;shiftY+=(e.y-prev.y)/stage.scalePx;prev=Qt.point(e.x,e.y);return}let orbit=pressedButtons===Qt.LeftButton&&(!overlay||exploring);let k=orbit?1:stage.scalePx;cameraStep((e.x-prev.x)/k,(e.y-prev.y)/k,orbit?0:1);prev=Qt.point(e.x,e.y)}
   onWheel:e=>{let f=Math.pow(1.12,e.angleDelta.y/120);if(adjustRef)stepRef(f);else session.look(f,0,2)}
  }
  Rectangle{
   visible:handles&&!adjustRef&&mode!==4;z:8;x:16;y:66;height:42;width:tools.width+12;radius:10;color:"#e4191b23";border.color:"#393e4a"
   Row{id:tools;x:6;y:4;spacing:4
    Key{visible:brush===0&&!fine;title:freeEdit?t("Free","自由"):t("Param","参数");active:freeEdit;onHit:freeEdit=!freeEdit}
    Key{visible:freeEdit&&brush===0;title:t("Mirror","镜像");active:mirrorEdit;onHit:mirrorEdit=!mirrorEdit}
    Key{visible:freeEdit&&brush===0;title:t("Depth","深度");active:depthEdit;onHit:{normalEdit=false;depthEdit=!depthEdit}}
    Key{visible:freeEdit&&brush===0&&!fine;title:isPinned(selectedPoint)?t("Unpin","解锁"):t("Pin","锁定");active:isPinned(selectedPoint);enabled:selectedPoint>=0;opacity:enabled?1:.45;onHit:session.pin(selectedPoint)}
    Slider{visible:freeEdit;width:102;height:34;from:4;to:56;value:falloff;onMoved:falloff=value;palette.highlight:"#adbff6"}
    Txt{visible:freeEdit;text:"R "+Math.round(falloff);anchors.verticalCenter:parent.verticalCenter;font.pixelSize:12}
   }
  }
  Rectangle{
   visible:handles&&!adjustRef&&mode!==4&&!fine;z:8;x:16;y:113;height:42;width:brushTools.width+12;radius:10;color:"#e4191b23";border.color:"#393e4a"
   Row{id:brushTools;x:6;y:4;spacing:4
    ComboBox{width:112;height:34;model:brushes;currentIndex:brush;onActivated:i=>{brush=i;freeEdit=true};palette.button:"#30333d";palette.buttonText:"#eef1fa";palette.text:"#e3e8fc";palette.base:"#24262e";palette.highlight:"#445678"}
    Txt{text:t("Detail","雕刻层");anchors.verticalCenter:parent.verticalCenter;font.pixelSize:12}
    Slider{id:mixBar;width:86;height:34;from:0;to:1;value:{let r=session.revision;return session.layerMix()}
     onPressedChanged:if(pressed)begin("Blend")
     onMoved:session.blend(value);palette.highlight:"#adbff6"}
    Txt{anchors.verticalCenter:parent.verticalCenter;text:Math.round(mixBar.value*100)+"%";font.pixelSize:12}
    Key{title:t("Clear","清空");onHit:session.eraseDetail()}
   }
  }
  MouseArea{
   id:paint;anchors.fill:parent;z:4;visible:brush>0&&handles&&!adjustRef&&mode!==4
   acceptedButtons:Qt.LeftButton;hoverEnabled:true;preventStealing:true;cursorShape:Qt.CrossCursor
   property point last
   onPressed:e=>{play.stop();last=Qt.point(e.x,e.y);session.brushDown(brush,e.x,e.y,width,height)}
   onPositionChanged:e=>{if(pressed){session.dab(e.x,e.y,e.x-last.x,e.y-last.y,width,height,falloff);last=Qt.point(e.x,e.y)}}
   onReleased:session.brushUp(false)
   onCanceled:session.brushUp(true)
   onWheel:e=>session.look(Math.pow(1.12,e.angleDelta.y/120),0,2)
   Rectangle{visible:paint.containsMouse;width:2*falloff*stage.scalePx;height:width;radius:width/2;x:paint.mouseX-width/2;y:paint.mouseY-height/2;color:"#129cbfff";border.color:"#cedfff"}
  }
  Canvas{
   id:mapError;objectName:"contourMap";anchors.fill:parent;z:1;visible:heat&&!exploring&&overlay&&!!photo
   property int rev:session.revision
   property string status:""
   property string signature:[nearHeat,cn,refIndex,shiftX,shiftY,magnify,twist,width,height,rev].join("/")
   onSignatureChanged:if(visible)refreshHeat.restart()
   onVisibleChanged:if(visible)refreshHeat.restart()
   Timer{id:refreshHeat;interval:95;onTriggered:mapError.requestPaint()}
   onPaint:{
    let ctx=getContext("2d");ctx.clearRect(0,0,width,height)
    if(!photo)return
    if(shiftX||shiftY||twist||magnify!==1){status=t("Reset alignment","请重新对齐");return}
    let res=session.measureContour(photo.key), pts=(nearHeat?res.nearest:res.rows)||[]
    if(!pts.length){status=t("No calibrated contour","无匹配的标定轮廓");return}
    for(let i=0;i<pts.length;i+=2){
     let a=pts[i],b=pts[i+1],err=Math.hypot(a.x-b.x,a.y-b.y)
     if(nearHeat){
      ctx.strokeStyle=err<1?"#a9caff":err<3?"#ffc181":"#fb527b"
      ctx.lineWidth=1.3;ctx.beginPath();ctx.moveTo(guide.x+a.x*guide.mult,guide.y+a.y*guide.mult)
      ctx.lineTo(guide.x+b.x*guide.mult,guide.y+b.y*guide.mult);ctx.stroke();continue
     }
     ctx.fillStyle=err<1?"#a9caff":err<3?"#ffc181":"#fb527b"
     ctx.fillRect(guide.x+Math.min(a.x,b.x)*guide.mult,guide.y+a.y*guide.mult,Math.max(2,err*guide.mult),Math.max(1,guide.mult))
    }
    status=(nearHeat?t("Nearest","双向最近"):t("Horizontal","水平扫描"))+t("   Mean ","   均值 ")+(nearHeat?res.nearMean:res.rowMean).toFixed(2)+t("   Max ","   峰值 ")+(nearHeat?res.nearPeak:res.rowPeak).toFixed(2)+" px"
   }
   Txt{anchors.right:parent.right;anchors.rightMargin:20;y:85;text:parent.status;color:"#ffffff";style:Text.Outline;styleColor:"#191b24"}
  }
  Rectangle{
   x:140;y:16;height:36;width:122;radius:8;color:"#202129";z:9;visible:handles&&!adjustRef&&mode!==4
   ComboBox{anchors.fill:parent;model:groupNames;currentIndex:groups.indexOf(group)
    onActivated:i=>loadGroup(groups[i])
    palette.button:"#292e3a";palette.buttonText:"#eff3fe";palette.text:"#f8f9fd";palette.base:"#252833";palette.highlight:"#445678"}
  }
  Rectangle{
   visible:fine;z:9;x:16;y:112;height:40;width:fineTools.width+10;radius:9;color:"#e4191b23"
   Row{id:fineTools;x:5;y:3;spacing:3
    Key{title:t("+ Point","＋点");active:adding;onHit:{adding=!adding;boxing=false}}
    Key{title:t("Box","框选");active:boxing;onHit:{boxing=!boxing;adding=false}}
    Key{title:t("Normal","法线");active:normalEdit;onHit:{normalEdit=!normalEdit;depthEdit=false}}
    Key{title:chosen.length&&finePin(chosen[0])?t("Unpin","解锁"):t("Pin","锁定");enabled:chosen.length>0;opacity:enabled?1:.45;onHit:session.pinFine(chosen)}
    Key{visible:curveMode;title:t("Whole","整段");onHit:chosen=fineIds.slice()}
    Key{title:t("Smooth","平滑");onHit:if(!session.soften(chosen,mirrorEdit))notify(t("Select a displaced area","请选择已移动区域"))}
    Txt{text:chosen.length+" / "+fineIds.length;anchors.verticalCenter:parent.verticalCenter;font.pixelSize:12}
   }
  }
  property var finePos:{let r=session.revision;return fine?session.projected(fineIds,width,height):[]}
  MouseArea{
   id:areaSelect;anchors.fill:parent;z:7;visible:fine&&(adding||boxing);preventStealing:true;cursorShape:Qt.CrossCursor
   property point start
   onPressed:e=>{play.stop();start=Qt.point(e.x,e.y)}
   onReleased:e=>{
    if(adding){
     let id=session.addFine(e.x,e.y,width,height,mirrorEdit)
     if(id){loadGroup("user");chosen=[id]}else notify(t("Choose exposed skin","请选择可编辑皮肤"))
    }else{
     let a=[]
     for(let i=0;i<stage.finePos.length;i++){let p=stage.finePos[i];if((p.x-e.x)*(p.x-start.x)<=0&&(p.y-e.y)*(p.y-start.y)<=0)a.push(fineIds[i])}
     chosen=a;boxing=false
    }
   }
   Rectangle{visible:parent.pressed&&boxing;x:Math.min(parent.mouseX,parent.start.x);y:Math.min(parent.mouseY,parent.start.y);width:Math.abs(parent.mouseX-parent.start.x);height:Math.abs(parent.mouseY-parent.start.y);color:"#259bb8ff";border.color:"#bfd6ff"}
  }
  Canvas{
   anchors.fill:parent;z:4;visible:fine&&curveMode
   property var pathPoints:stage.finePos
   onPathPointsChanged:if(visible)requestPaint()
   onVisibleChanged:if(visible)requestPaint()
   onPaint:{
    let ctx=getContext("2d"),p=pathPoints
    ctx.clearRect(0,0,width,height)
    if(p.length<2)return
    ctx.beginPath();ctx.moveTo(p[0].x,p[0].y)
    for(let i=0;i<p.length-1;i++){
     let a=p[Math.max(i-1,0)],b=p[i],c=p[i+1],d=p[Math.min(i+2,p.length-1)]
     ctx.bezierCurveTo(b.x+(c.x-a.x)/6,b.y+(c.y-a.y)/6,c.x-(d.x-b.x)/6,c.y-(d.y-b.y)/6,c.x,c.y)
    }
    ctx.strokeStyle="#b8ccff";ctx.lineWidth=1.8;ctx.stroke()
   }
  }
  Repeater{model:fine?fineIds:[]
   Item{
    required property int index
    required property string modelData
    property point pos:stage.finePos[index]||Qt.point(-100,-100)
    property bool pick:chosen.indexOf(modelData)>=0
    property bool frozen:finePin(modelData)
    x:pos.x-6;y:pos.y-6;width:12;height:12;z:pick?6:5
    objectName:"fine-"+modelData
    Rectangle{anchors.centerIn:parent;width:parent.pick?18:touchPoint.containsMouse?13:8;height:width;radius:width/2
     color:parent.frozen?"#a06334":parent.pick?"#b0445784":"#ad1b1c24";border.color:"#f2f5ff"
     Rectangle{anchors.centerIn:parent;width:2.5;height:width;radius:2;color:"white"}
    }
    Rectangle{id:pinHalo;anchors.centerIn:parent;visible:parent.pick;width:23;height:width;radius:15;color:"transparent";border.color:"#c8d8ff"
     SequentialAnimation on scale{running:pinHalo.visible;loops:Animation.Infinite;NumberAnimation{from:.88;to:1.28;duration:640} NumberAnimation{from:1.28;to:.88;duration:640}}}
    MouseArea{
     id:touchPoint;anchors.fill:parent;hoverEnabled:true;preventStealing:true;property point last
     ToolTip.visible:containsMouse&&!pressed;ToolTip.text:modelData
     onPressed:e=>{
      play.stop()
      if(e.modifiers&Qt.ControlModifier){chosen=chosen.includes(modelData)?chosen.filter(s=>s!==modelData):chosen.concat([modelData]);return}
      if((e.modifiers&Qt.ShiftModifier)||!chosen.includes(modelData))chosen=[modelData]
      last=mapToItem(stage,e.x,e.y)
      session.fineDown(modelData,chosen)
     }
     onPositionChanged:e=>{if(!pressed)return;let p=mapToItem(stage,e.x,e.y);session.fineDrag(p.x-last.x,p.y-last.y,stage.scalePx,falloff,mirrorEdit,normalEdit?2:depthEdit?1:0);last=p}
     onReleased:session.fineUp(false)
     onCanceled:session.fineUp(true)
    }
   }
  }
  property var pts:{let r=session.revision;return (handles||mode===4)?session.points(width,height,mode===4):[]}
  Canvas{anchors.fill:parent;visible:mode===4;property var pts:stage.pts;onPtsChanged:requestPaint()
   onPaint:{let c=getContext("2d");c.clearRect(0,0,width,height);if(pts.length!==3)return;c.lineWidth=2;c.strokeStyle="#9aafe0";c.beginPath();for(let i of [1,0,2])c.lineTo(pts[i].x,pts[i].y);c.stroke()}}
  Repeater{
   model:mode===4?3:handles&&brush===0&&!fine?30:0
   Item{
    id:dot
    required property int index
    objectName:"handle"+index
    property point loc:stage.pts[index]||Qt.point(0,0)
    property bool picked:mode!==4&&selectedPoint===index&&!adjustRef
    visible:(mode===4||index!==25||Math.abs(stage.viewAngle)>35)&&!adjustRef
    width:20;height:20;x:loc.x-10;y:loc.y-10;z:picked?3:2
    Rectangle{
     id:pulse;anchors.centerIn:parent;visible:dot.picked
     property real phase:0
     width:32+phase*22;height:width;radius:width/2;color:"transparent";border.width:1.4;border.color:"#e2ecff";opacity:.82-.65*phase
     SequentialAnimation on phase {
      running:dot.picked&&dot.visible;loops:Animation.Infinite
      NumberAnimation{from:0;to:1;duration:820;easing.type:Easing.InOutSine}
      NumberAnimation{from:1;to:0;duration:820;easing.type:Easing.InOutSine}
     }
    }
    Rectangle{
     anchors.centerIn:parent;width:dot.picked?31:grip.containsMouse?20:16;height:width;radius:width/2
     antialiasing:true;color:isPinned(index)?"#dba2623a":dot.picked?"#9b303848":"#a221222a";border.color:dot.picked?"#edf4ff":"#e9ffffff";border.width:dot.picked?1.75:1.4
     Behavior on width{NumberAnimation{duration:130;easing.type:Easing.OutCubic}}
     Rectangle{anchors.centerIn:parent;width:parent.width+2;height:width;radius:width/2;color:"transparent";border.width:1;border.color:"#50202530"}
     Rectangle{anchors.centerIn:parent;width:dot.picked?5:4.4;height:width;radius:3;color:"white"}
    }
    MouseArea{
     id:grip;anchors.fill:parent;hoverEnabled:true;enabled:mode!==4&&!adjustRef;cursorShape:Qt.SizeAllCursor;preventStealing:true
     property point last
     onPressed:e=>{play.stop();selectedPoint=index;session.pointDown(index,stage.width,stage.height);last=mapToItem(stage,e.x,e.y)}
     onPositionChanged:e=>{if(!pressed)return;let p=mapToItem(stage,e.x,e.y);if(freeEdit)session.localDrag(index,p.x-last.x,p.y-last.y,stage.scalePx,falloff,mirrorEdit,depthEdit);else session.drag(index,p.x-last.x,p.y-last.y,stage.scalePx);last=p}
     onReleased:{if(session.pointUp(stage.width,stage.height,automatic,false))selected=-1}
     onCanceled:session.pointUp(stage.width,stage.height,false,true)
    }
   }
  }
  Rectangle{x:16;y:16;width:118;height:32;z:5;color:"#b71a1b23";radius:8;Txt{anchors.centerIn:parent;text:sideOpen?t("‹  Library","‹  收起图库"):t("›  Library","›  展开图库");color:accent;font.pixelSize:13}MouseArea{anchors.fill:parent;onClicked:sideOpen=!sideOpen}}
  Row{z:5;anchors.right:parent.right;anchors.rightMargin:16;y:16;spacing:4
   Key{visible:exploring;title:t("Return","返回标定");active:true;onHit:returnCamera()}
   Key{title:t("Lock","锁视角");active:cameraLock;onHit:{returnCamera();cameraLock=!cameraLock}}
   Key{id:viewsKey;title:t("Views  ▾","视角  ▾");onHit:viewsMenu.open()
    Menu{id:viewsMenu;y:parent.height+4;palette.window:"#22232c";palette.windowText:"#f2f4fc";palette.highlight:"#45526e"
     Repeater{model:viewNames;MenuItem{required property int index;required property string modelData;text:modelData+(index<6?"    Ctrl+"+(index+1):"");onTriggered:presetView(index)}}
    }
   }
   Key{title:day?t("☾  Dark","☾  暗色"):t("☀  Day","☀  白昼");onHit:day=!day}
  }
  Txt{anchors.horizontalCenter:parent.horizontalCenter;anchors.bottom:parent.bottom;anchors.bottomMargin:25;visible:stage.width>1120;text:handles&&selectedPoint>=0?pointNames[selectedPoint]:t("Press K to set a key","按 K 保存当前姿态");font.pixelSize:12;color:day?"#323747":"#c9ccd6";style:Text.Outline;styleColor:day?"#d5dce9":"#202129"}
  Row{z:5;anchors.bottom:parent.bottom;anchors.bottomMargin:16;x:16;spacing:5
   Key{title:t("Handles","控制点");active:handles;onHit:handles=!handles}
   Key{title:t("Contact","接触");enabled:{let r=session.revision;return session.hasRegions()} opacity:enabled?1:.4;active:{let r=session.revision;return session.guarded()} onHit:session.toggleGuard()}
   Key{title:t("Clay · F","白模 F");onHit:showClay()}
   Key{visible:fitAvailable;title:t("Fit","拟合");onHit:{play.stop();notify(ioMessage(session.fitCandidate()));selected=0}}
   Key{title:t("Set A","记为 A");onHit:session.remember()}
   Key{title:t("Hold A","按住看 A");MouseArea{anchors.fill:parent;onPressed:{play.stop();session.showRef(true)} onReleased:session.showRef(false);onCanceled:session.showRef(false)}}
  }
  Rectangle{width:144;height:38;radius:9;color:"#d417181e";anchors.right:parent.right;anchors.bottom:parent.bottom;anchors.margins:16
   Key{title:"−";plain:true;onHit:cameraStep(.89,0,2)}
   Txt{anchors.centerIn:parent;text:{let r=session.revision;return Math.round(100*session.zoom())+"%"}}
   Key{title:"+";anchors.right:parent.right;plain:true;onHit:cameraStep(1.12,0,2)}
  }
  Rectangle{visible:message!=="";color:"#e613161a";width:tip.width+38;height:42;radius:10;anchors.horizontalCenter:parent.horizontalCenter;y:66;Txt{id:tip;text:message;anchors.centerIn:parent;color:accent}}
 }
 property bool looping:true
 property bool automatic:false
 function finish(){if(automatic)session.key(false)}
 component Transport:Rectangle {
  id:control
  required property string glyph
  property string hint
  property bool main:glyph==="play"||glyph==="pause"
  property bool lit:false
  signal hit()
  width:main?38:34;height:width;radius:width/2
  anchors.verticalCenter:parent.verticalCenter
  color:main?(m.containsMouse?"#ffffff":"#dee8ff"):m.containsMouse?"#373a46":lit?"#293043":"transparent"
  scale:m.pressed ? .94 : 1
  Behavior on scale {NumberAnimation{duration:80}}
  ToolTip.visible:m.containsMouse
  ToolTip.delay:380
  ToolTip.text:hint
  Canvas {
   id:g;anchors.centerIn:parent;width:24;height:24;antialiasing:true
   property string shape:control.glyph
   property color ink:control.main?"#151721":control.lit?"#b9ccff":"#d5d7e0"
   onInkChanged:requestPaint()
   onShapeChanged:requestPaint()
   onPaint:{
    let c=getContext("2d");c.clearRect(0,0,24,24);c.save();c.lineWidth=1.55;c.lineCap="round";c.lineJoin="round";c.fillStyle=ink;c.strokeStyle=ink
    function path(points,solid){c.beginPath();c.moveTo(points[0],points[1]);for(let i=2;i<points.length;i+=2)c.lineTo(points[i],points[i+1]);if(solid){c.closePath();c.fill()}else c.stroke()}
    if(shape==="play")path([8,5,19,12,8,19],true)
    if(shape==="pause"){c.fillRect(7,5,3.4,14);c.fillRect(14,5,3.4,14)}
    if(shape==="prev"||shape==="next"){if(shape==="prev"){c.translate(24,0);c.scale(-1,1)}path([6,6,15,12,6,18,6,6]);path([18,6,18,18])}
    if(shape==="loop"){for(let k=0;k<2;k++){c.beginPath();c.moveTo(4.5,12);c.quadraticCurveTo(4.5,6.5,9,6.5);c.lineTo(18,6.5);c.stroke();path([15,3.5,18,6.5,15,9.5]);c.translate(24,24);c.rotate(Math.PI)}}
    if(shape==="record"){c.fillStyle="#fb898c";c.beginPath();c.arc(12,12,control.lit?4.3:6,0,Math.PI*2);c.fill();if(control.lit){c.strokeStyle="#fb898c";c.beginPath();c.arc(12,12,8,0,Math.PI*2);c.stroke()}}
    if(shape==="eye"){c.beginPath();c.moveTo(2.5,12);c.quadraticCurveTo(12,0,21.5,12);c.quadraticCurveTo(12,24,2.5,12);c.stroke();c.beginPath();c.arc(12,12,3,0,Math.PI*2);c.stroke()}
    if(shape==="diamond"){path([12,3,20,12,12,21,4,12,12,3]);path([12,9,15,12,12,15,9,12],true)}
    if(shape==="delete"){path([5,7,19,7]);path([7,7,8,20,16,20,17,7]);path([10,5,10,4,14,4,14,5]);path([11,10,11,17]);path([14,10,14,17])}
    c.restore()
   }
  }
  MouseArea{id:m;anchors.fill:parent;hoverEnabled:true;cursorShape:Qt.PointingHandCursor;onClicked:control.hit()}
 }
 Shortcut{sequence:"Space";onActivated:playback()}
 Shortcut{sequence:"Left";onActivated:jump(session.frame-1)}
 Shortcut{sequence:"Right";onActivated:jump(session.frame+1)}
 Rectangle{
  id:timeline;anchors.bottom:parent.bottom;anchors.left:parent.left;anchors.right:rail.left;height:116;color:"#1c1d24"
  Rectangle{width:parent.width;height:1;color:"#343640"}
  Row{x:16;y:18;spacing:9
   Rectangle{y:3;width:15;height:14;radius:2;color:"transparent";border.color:"#b4b9c8"
    Row{spacing:2;x:3;y:3;Repeater{model:3;Rectangle{width:1.6;height:8;color:"#b4b9c8"}}}}
   Txt{text:t("Timeline","时间轴");font.pixelSize:14;font.weight:550}
   Txt{text:session.stamps.length+t(" keys"," 帧");color:"#989eae";font.pixelSize:12;y:2}
  }
  Row{anchors.horizontalCenter:parent.horizontalCenter;y:9;spacing:6;height:42
   Transport{glyph:"record";lit:automatic;hint:automatic?t("Disable auto key","关闭自动关键帧"):t("Enable auto key","开启自动关键帧");onHit:automatic=!automatic}
   Transport{glyph:"prev";hint:t("Previous frame · ←","上一帧 · ←");onHit:jump(session.frame-1)}
   Transport{objectName:"playCircle";glyph:play.running?"pause":"play";hint:play.running?t("Pause · Space","暂停 · 空格"):t("Play · Space","播放 · 空格");onHit:playback()}
   Transport{glyph:"next";hint:t("Next frame · →","下一帧 · →");onHit:jump(session.frame+1)}
   Transport{glyph:"loop";hint:t("Loop","循环播放");lit:looping;onHit:looping=!looping}
   Item{width:9;height:1}
   Txt{text:(session.frame/30).toFixed(2).padStart(5,"0");height:42;font.pixelSize:14;font.family:"Consolas"}
   Txt{text:" /  14.00";height:42;font.pixelSize:14;font.family:"Consolas";color:"#a9aebc"}
  }
  Row{anchors.right:parent.right;anchors.rightMargin:13;y:9;height:42;spacing:5
   Transport{glyph:"eye";hint:t("Handles","显示控制点");lit:handles;onHit:handles=!handles}
   Transport{glyph:"diamond";hint:t("Next key","下一个关键帧");onHit:jump(Math.min(420,...session.stamps.filter(k=>k>session.frame)))}
   Key{anchors.verticalCenter:parent.verticalCenter;title:t("◇   Set key","◇   设关键帧");color:"#313746";border.color:"#596478";onHit:{play.stop();session.key(false)}}
   Transport{glyph:"delete";hint:t("Delete key","删除当前关键帧");onHit:{play.stop();session.key(true)}}
  }
  Item{x:17;y:60;width:parent.width-34;height:54
   Repeater{model:141;Rectangle{required property int index;x:parent.width*index/140;y:24-height;height:index%10===0?9:4;width:1;color:"#555966"
    Txt{visible:index%10===0;text:(index/10)+"s";font.pixelSize:11;color:"#aeb1bf";anchors.horizontalCenter:parent.horizontalCenter;y:-17}}}
   Rectangle{height:14;width:parent.width;color:"#2b2d37";y:28;radius:3}
   Repeater{model:session.stamps;Rectangle{required property int modelData;x:parent.width*modelData/420-3.5;y:31.5;width:7;height:7;rotation:45;radius:1;color:modelData===session.frame?accent:"#d8dae5"}}
   Rectangle{height:46;width:2;x:parent.width*session.frame/420;color:accent;Rectangle{width:10;height:11;radius:3;color:accent;x:-4}}
   MouseArea{anchors.fill:parent;onPressed:e=>jump(Math.round(e.x/width*420));onPositionChanged:e=>{if(pressed)jump(Math.round(e.x/width*420))}}
  }
 }
 property int selectedPoint:-1
 property var pointNames:cn?["左外眼角","左内眼角","右内眼角","右外眼角","左上眼睑","右上眼睑","左嘴角","右嘴角","上唇中央","下唇中央","下巴","鼻尖","左鼻翼","右鼻翼","鼻梁","左眉弓","右眉弓","左面颊","右面颊","左耳","右耳","左太阳穴","右太阳穴","头顶","前额","后脑","左下颌角","右下颌角","左唇峰","右唇峰"]:["Left outer eye","Left inner eye","Right inner eye","Right outer eye","Left upper lid","Right upper lid","Left mouth corner","Right mouth corner","Upper lip","Lower lip","Chin","Nose tip","Left nostril","Right nostril","Nose bridge","Left brow","Right brow","Left cheek","Right cheek","Left ear","Right ear","Left temple","Right temple","Crown","Forehead","Back of head","Left jaw angle","Right jaw angle","Left lip peak","Right lip peak"]
 function changeText(rec){
  let a=rec.split("|")
  function signed(v){return (Number(v)>0?"+":"")+Number(v).toFixed(1)}
  return "X "+signed(a[1])+"   Y "+signed(a[2])+" px   ·   F"+a[3]
 }
 function rollback(step){
  play.stop()
  let entry=records[step]
  session.restore(step>position?step:Math.max(0,step-1))
  if(entry&&entry.startsWith("@")){selectedPoint=Number(entry.split("|")[0].slice(1));handles=true;adjustRef=false}
 }
 property bool cn:false
 property bool general:false
 property bool logOpen:false
 property bool sideOpen:true
 property int columns:2
 property var catalog:[]
 property var imports:[]
 property var pictures:imports.concat(catalog)
 property int refIndex:-1
 property var photo:pictures[refIndex]||null
 property bool overlay:false
 property bool adjustRef:false
 property real opacityRef:.42
 property real shiftX:0
 property real shiftY:0
 property real magnify:1
 property real twist:0
 property var tracks:({})
 property var records:["Start"]
 property int position:0
 function t(en,zh){return cn?zh:en}
 function notify(s){message=s;notice.restart()}
 function ioMessage(s){
  if(cn)return s
  const labels={"请使用本地文件":"Choose a local file","角色数据或版本不匹配":"Incompatible character file","请另选未使用的文件名":"Choose a new filename","写入失败":"Write failed","导出失败":"Export failed"}
  return labels[s]||s.replace("已载入","Loaded").replace("已保存","Saved")
 }
 function historyName(s){
  if(s.startsWith("Brush "))return brushes[Number(s.slice(6))]
  if(s.startsWith("@"))return pointNames[Number(s.split("|")[0].slice(1))];if(s.startsWith("Pose "))return tags[Number(s.slice(5))]
  if(s.startsWith("#"))return fields[0][Number(s.slice(1))]
  if(!cn)return s
  return ({"Start":"初始状态","Edit":"调整参数","Load":"载入角色","Import":"导入图片","Reference":"切换参考图","Align":"参考图对齐","Opacity":"参考图透明度","Remove":"移出图库","Drag":"拖动五官","Reset":"重置参数","Set key":"设置关键帧","Delete key":"删除关键帧","Gaze":"双眼视线","Visibility":"显示参考图"})[s]||s
 }
 function snap(){return JSON.stringify([imports,refIndex,overlay,opacityRef,shiftX,shiftY,magnify,twist,tracks,selected,migrated,page,selectedPoint,freeEdit,mirrorEdit,depthEdit,falloff])}
 function recall(json){if(!json)return;let d=JSON.parse(json);imports=d[0];refIndex=d[1];overlay=d[2];opacityRef=d[3];shiftX=d[4];shiftY=d[5];magnify=d[6];twist=d[7];tracks=d[8];selected=d[9];migrated=d[10];page=d[11];selectedPoint=d[12];if(d.length>=17){freeEdit=d[13];mirrorEdit=d[14];depthEdit=d[15];falloff=d[16]}adjustRef=false}
 function rememberAlignment(){if(photo)tracks[photo.url]=[shiftX,shiftY,magnify,twist,session.angle()]}
 function choosePhoto(i,record=true){
  returnCamera()
  play.stop();if(record)session.checkpoint("Reference")
  rememberAlignment();refIndex=i;overlay=!!photo;adjustRef=!!photo&&photo.key==="+"
  let f=photo?tracks[photo.url]:null
  shiftX=f?f[0]:0;shiftY=f?f[1]:0;magnify=f?f[2]:1;twist=f?f[3]:0
  session.look(f?f[4]:photo?photo.yaw:0,0,3)
 }
 function addImages(urls){
  let ok=[];for(let i=0;i<urls.length;i++){let a=session.imageInfo(urls[i]);if(a.url&&!ok.some(x=>x.url===a.url))ok.push(a)}
  if(!ok.length){notify(t("No readable local images","没有可读取的本地图片"));return}
  play.stop();session.checkpoint("Import");rememberAlignment();refIndex=-1;imports=ok.concat(imports.filter(x=>!ok.some(y=>x.url===y.url)));logOpen=false;sideOpen=true
  choosePhoto(0,false);grid.positionViewAtBeginning()
  if(ok.length!==urls.length)notify(t("Imported ","已导入 ")+ok.length+" / "+urls.length)
 }
 function removeImage(){
  if(refIndex<0||refIndex>=imports.length)return
  session.checkpoint("Remove");let i=refIndex;refIndex=-1;imports=imports.filter((x,j)=>j!==i);choosePhoto(pictures.length?0:-1,false)
 }
 function switchOverlay(){returnCamera();if(photo){session.checkpoint("Visibility");overlay=!overlay;adjustRef=false}}
 function alignView(angle){
  if(overlay&&photo&&photo.key!=="+"){
   let i=pictures.findIndex(p=>p.key===(angle===0?"07_02":angle===-90?"07_04":"07_01"))
   if(i>=0){choosePhoto(i);return}
  }
  if(overlay&&photo)session.checkpoint("Align")
  session.look(angle,0,3)
 }
 function back(forward){play.stop();session.undo(forward)}
 function stepRef(factor){if(!photo)return;session.checkpoint("Align");magnify=Math.min(6,Math.max(.12,magnify*factor))}
 Connections{target:session
  function onSaving(){session.capture(snap())}
  function onRestoring(state){recall(state)}
  function onIdentityChanged(){previewUpdate.restart()}
  function onChanged(){if(group==='user')rebuildCustom()}
  function onHistoryChanged(){records=session.history();position=session.cursor();if(!testing)recovery.restart()}
 }
 FileDialog{id:loadPhotos;title:t("Import references","导入参考图");fileMode:FileDialog.OpenFiles;nameFilters:[t("Images","图片")+" (*.png *.jpg *.jpeg *.bmp *.webp)"];onAccepted:addImages(selectedFiles)}
 Shortcut{sequence:"R";onActivated:switchOverlay()}
 Shortcut{sequence:"Ctrl+I";onActivated:loadPhotos.open()}
 Rectangle {
  id:leftRail;visible:sideOpen;width:visible?(root.width<1350?218:262):0;anchors.top:top.bottom;anchors.bottom:timeline.top;color:surface
  Rectangle{width:1;height:parent.height;anchors.right:parent.right;color:borderColor}
  Row{x:13;y:14;spacing:4
   Key{title:t("Images","图库")+"  "+pictures.length;width:(leftRail.width-30)/2;plain:logOpen;color:logOpen?"transparent":"#333641";onHit:logOpen=false}
   Key{title:t("History","历史")+"  "+position;width:(leftRail.width-30)/2;plain:!logOpen;color:logOpen?"#333641":"transparent";onHit:logOpen=true}
  }
  Item{visible:!logOpen;anchors.fill:parent;anchors.topMargin:60
   Key{x:14;title:t("+  Import","＋  导入");width:parent.width-112;active:true;onHit:loadPhotos.open()}
   Row{anchors.right:parent.right;anchors.rightMargin:14;spacing:4
    Repeater{model:2;Key{required property int index;title:index===0?"1":"2";size:19;width:36;color:columns===index+1?"#3c4151":"#22242b";onHit:columns=index+1}}
   }
   GridView{
    id:grid;x:12;y:47;width:parent.width-24;height:parent.height-y-245;clip:true;model:pictures;cellWidth:width/columns;cellHeight:cellWidth*1.03+23
    ScrollBar.vertical:ScrollBar{}
    delegate:Item{
     required property int index;required property var modelData;width:grid.cellWidth;height:grid.cellHeight
     Rectangle{anchors.fill:parent;anchors.margins:4;color:"#282a32";radius:8
      Image{x:3;y:3;width:parent.width-6;height:parent.height-29;source:modelData.url;sourceSize.width:440;autoTransform:true;asynchronous:true;fillMode:Image.PreserveAspectFit;mipmap:true}
      Txt{anchors.left:parent.left;anchors.leftMargin:6;anchors.right:parent.right;anchors.rightMargin:6;height:25;anchors.bottom:parent.bottom;font.pixelSize:11;elide:Text.ElideRight;horizontalAlignment:Text.AlignHCenter;text:(modelData.key==="+"?"":modelData.key.replace("_",".")+"  ")+(cn?modelData.zh:modelData.en)}
      Rectangle{anchors.fill:parent;radius:8;color:"transparent";border.width:refIndex===index?2:1;border.color:refIndex===index?accent:borderColor}
      MouseArea{anchors.fill:parent;cursorShape:Qt.PointingHandCursor;onClicked:choosePhoto(index)}
     }
    }
    Txt{visible:!pictures.length;anchors.centerIn:parent;width:parent.width-15;wrapMode:Text.WordWrap;color:"#abb2c1";horizontalAlignment:Text.AlignHCenter;text:t("Drop images here\nor use Import","拖入图片或点击导入")}
   }
   Rectangle{height:236;width:parent.width;anchors.bottom:parent.bottom;color:"#191a20"
    Rectangle{width:parent.width;height:1;color:borderColor}
    Column{x:14;y:11;spacing:7;width:parent.width-28;enabled:!!photo;opacity:enabled?1:.45
     Row{spacing:5
      Key{title:t("Overlay","叠加");width:(leftRail.width-33)/2;active:overlay;onHit:switchOverlay()}
      Key{title:t("Align","对齐");width:(leftRail.width-33)/2;active:adjustRef;onHit:{overlay=true;adjustRef=!adjustRef}}
     }
     Item{width:parent.width;height:21;Txt{text:t("Opacity","不透明度");font.pixelSize:13}Txt{anchors.right:parent.right;text:Math.round(opacityRef*100)+"%";color:accent}}
     Slider{id:opacityControl;objectName:"opacityControl";width:parent.width;height:20;value:opacityRef;onPressedChanged:if(pressed)session.checkpoint("Opacity");onMoved:opacityRef=value
      background:Rectangle{x:6;y:9;width:parent.width-12;height:3;color:"#494e61";Rectangle{width:parent.width*opacityControl.visualPosition;height:3;color:accent}}
      handle:Rectangle{width:12;height:12;radius:6;color:"#f1f4ff";x:opacityControl.visualPosition*(opacityControl.width-12);y:4}}
     Row{spacing:4
      Key{title:"−";width:32;onHit:stepRef(.98)}
      Txt{width:leftRail.width-162;height:34;horizontalAlignment:Text.AlignHCenter;text:Math.round(magnify*100)+"%";font.pixelSize:12}
      Key{title:"+";width:32;onHit:stepRef(1.02)}
      Key{title:"↺";width:27;onHit:{session.checkpoint("Align");twist-=.5}}
      Key{title:"↻";width:27;onHit:{session.checkpoint("Align");twist+=.5}}
     }
     Row{spacing:5
      Key{title:t("Reset fit","重新对齐");size:12;onHit:{session.checkpoint("Align");magnify=1;shiftX=0;shiftY=0;twist=0;session.look(photo.yaw,0,3)}}
      Key{visible:fitAvailable&&photo&&photo.key!=="+";title:t("Error","误差");active:heat;onHit:{heat=!heat;overlay=true}}
      Key{visible:refIndex<imports.length;title:t("Remove","移出");size:12;onHit:removeImage()}
     }
     Key{visible:heat&&overlay&&!!photo;title:(nearHeat?t("Nearest","双向最近距离"):t("Horizontal","水平扫描距离"))+"   ·   H";onHit:nearHeat=!nearHeat}
     Txt{visible:!heat||!overlay;width:parent.width;wrapMode:Text.WordWrap;color:"#a9afbf";font.pixelSize:11;text:adjustRef?t("Drag image · Shift + wheel to scale","拖图 · Shift + 滚轮缩放图片"):t("Alt + drag · Orbit    MMB · Pan","Alt + 左拖旋转　中键平移")}
    }
   }
  }
  ListView{
   visible:logOpen;anchors.fill:parent;anchors.topMargin:60;clip:true;model:records.length;verticalLayoutDirection:ListView.TopToBottom
   onCountChanged:positionViewAtBeginning()
   delegate:Rectangle{required property int index;property int step:records.length-1-index;width:leftRail.width-20;property string rec:records[step]||"";property bool moved:rec.startsWith("@");x:10;height:moved?63:40;radius:6;color:step===position?"#363b49":"transparent"
    Txt{x:12;height:moved?32:40;width:parent.width-26;elide:Text.ElideRight;text:String(step).padStart(2,"0")+"     "+historyName(records[step]||"");color:step>position?"#898e9c":accent}
    Txt{visible:moved;x:12;y:32;font.family:"Consolas";font.pixelSize:12;color:"#aeb5c6";text:moved?changeText(rec):""}
    MouseArea{anchors.fill:parent;hoverEnabled:true;cursorShape:Qt.PointingHandCursor;onClicked:rollback(step)
     ToolTip.visible:containsMouse;ToolTip.delay:420;ToolTip.text:step>position?t("Redo through here","重做到此处"):t("Undo this and later changes","撤回本次及后续操作")}
   }
  }
 }
 DropArea{anchors.fill:parent;onDropped:d=>{if(d.hasUrls)addImages(d.urls)}}
}
