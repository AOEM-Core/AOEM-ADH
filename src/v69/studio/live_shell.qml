import QtQuick
import QtQuick.Window
import AOEM.ASR 1.0

Window {
    id: root
    visible: true
    width: Math.min(1440, Screen.desktopAvailableWidth - 60)
    height: Math.min(920, Screen.desktopAvailableHeight - 100)
    minimumWidth: 940
    minimumHeight: 580
    property bool reference: false
    property bool day: true
    property bool frozen: false
    property bool english: true
    property string stateLabel: "WAIT"
    title: "ASR Studio   /   Live 14.69   ·   " + view.revision
    color: "#17181e"
    function tr(en, zh) { return english ? en : zh }
    function reloadMesh() { if (!frozen) stateLabel = view.reload(reference) }
    function toggleWire() { view.wire = !view.wire }
    function orbit(yaw, zoom) { view.look(yaw, zoom, 3) }
    function choose(index) {
        switch(index) {
        case 0: reference = !reference; frozen = false; reloadMesh(); break
        case 1: frozen = !frozen; reloadMesh(); break
        case 2: orbit(0, 1); break
        case 3: orbit(-45, 1); break
        case 4: orbit(-90, 1); break
        case 5: orbit(180, 1); break
        case 6: orbit(0, 2.2); break
        case 7: toggleWire(); break
        case 8: day = !day; break
        case 9: english = !english; break
        }
    }
    Component.onCompleted: reloadMesh()
    Timer { interval: 250; running: !root.frozen; repeat: true; onTriggered: root.reloadMesh() }
    Shortcut { sequence: "W"; onActivated: root.toggleWire() }
    Shortcut { sequence: "Space"; onActivated: root.choose(0) }
    Shortcut { sequence: "F"; onActivated: root.orbit(0, 1) }
    Rectangle {
        anchors.fill: parent
        anchors.topMargin: 60
        anchors.bottomMargin: 44
        gradient: Gradient {
            GradientStop { position: 0; color: root.day ? "#eeeef9" : "#404450" }
            GradientStop { position: 1; color: root.day ? "#c2c4db" : "#22232b" }
        }
        clip: true
        LiveView { id: view; anchors.fill: parent; sampleCount: 4 }
        MouseArea {
            anchors.fill: parent
            acceptedButtons: Qt.LeftButton | Qt.MiddleButton | Qt.RightButton
            property point last
            onPressed: m => last = Qt.point(m.x, m.y)
            onPositionChanged: m => {
                let dx=m.x-last.x, dy=m.y-last.y
                last=Qt.point(m.x,m.y)
                if(m.buttons) view.look(dx,dy,(m.buttons & Qt.LeftButton) ? 0 : 1)
            }
            onWheel: w => view.look(Math.pow(1.12,w.angleDelta.y/120),0,2)
        }
    }
    Image { x: 18; y: 15; width: 30; height: 30; source: "qrc:/ui/AOEM.png"; fillMode: Image.PreserveAspectFit }
    Text { x: 58; y: 17; color: "#f6f7ff"; font.pixelSize: 19; font.bold: true; text: "ASR Studio" }
    Row {
        anchors.right: parent.right
        anchors.rightMargin: 16
        y: 12
        spacing: 6
        Repeater {
            model: [root.reference ? root.tr("Live","返回实时") : root.tr("Reference","基线对照"),
                    root.frozen ? root.tr("Resume","继续更新") : root.tr("Pause","暂停更新"),
                    root.tr("Front","正面"),"45°","90°",root.tr("Back","背面"),root.tr("Eyes","眼部"),
                    view.wire ? root.tr("Clay","白模") : root.tr("Wire","布线"),
                    root.day ? root.tr("Night","暗色") : root.tr("Day","亮色"),root.english ? "中文" : "EN"]
            Rectangle {
                required property int index
                required property string modelData
                width: caption.width + (root.width<1020 ? 16 : 24)
                height: 36
                radius: 7
                color: mouse.containsMouse ? "#485069" : index===7 ? "#c2d2ff" : "#2b2e39"
                Text {
                    id: caption
                    anchors.centerIn: parent
                    text: modelData
                    color: index===7 && !mouse.containsMouse ? "#1a254a" : "#ebefff"
                    font.pixelSize: 14
                }
                MouseArea { id: mouse; anchors.fill: parent; hoverEnabled: true; onClicked: root.choose(index) }
            }
        }
    }
    Text {
        x: 18; anchors.bottom: parent.bottom; anchors.bottomMargin: 12
        color: root.stateLabel==="OK" ? "#c0ceff" : "#ffbd88"
        font.pixelSize: 14
        text: (root.stateLabel!=="OK" ? root.stateLabel : root.reference ? root.tr("REFERENCE","对照") :
                root.frozen ? root.tr("PAUSED","暂停") : "LIVE") + "    /    " + view.revision +
                "    ·    " + view.vertices + root.tr(" vertices"," 顶点") +
                "    ·    " + view.quads + root.tr(" quads"," 四边形")
    }
    Text {
        anchors.right: parent.right; anchors.rightMargin: 20; anchors.bottom: parent.bottom; anchors.bottomMargin: 12
        color: "#bbbfcf"; font.pixelSize: 14
        text: root.tr("LMB orbit    RMB pan    Wheel zoom    W wire    Space compare", "左键旋转    右键平移    滚轮缩放    W 布线    空格对照")
    }
}
