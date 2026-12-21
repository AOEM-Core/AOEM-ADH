import QtQuick
import QtQuick.Window
import "../asr" as Asr
Window {
 visible:true;width:1360;height:900;color:"#101116";title:"ASR • Module host test"
 Text { x:24;y:10;color:"#b8c5cd";text:"HOST TEST    /    Embedded ASR editor";font.pixelSize:16 }
 Asr.Editor { anchors.fill:parent;anchors.topMargin:42;anchors.leftMargin:16;anchors.rightMargin:16;assetDirectory:assetRoot }
}
