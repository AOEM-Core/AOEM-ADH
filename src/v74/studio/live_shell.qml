import QtQuick
import QtQuick.Window
import AOEM.ASR 1.0

Window {
    id: root
    readonly property bool testing: Qt.application.arguments.some(a => a.endsWith("-check") || a === "--check")
    flags: testing ? Qt.Tool | Qt.WindowDoesNotAcceptFocus | Qt.WindowTransparentForInput : Qt.Window
    visible: true
    width: Math.min(1440, Screen.desktopAvailableWidth - 60)
    height: Math.min(920, Screen.desktopAvailableHeight - 100)
    minimumWidth: 980
    minimumHeight: 580
    property bool reference: false
    property bool use09: false
    property string alert: ""
    readonly property string family: use09 ? "V09B" : "V13"
    property bool day: true
    property bool frozen: false
    property bool english: false
    property string stateLabel: "WAIT"
    title: "ASR Studio   /   Live 14.74   ·   " + view.revision
    color: "#17181e"
    function tr(en, zh) { return english ? en : zh }
    property int profileStep: -1
    property bool initialPose: true
    function nextProfile() {
        profileStep=(profileStep+1)%3
        view.profile([-73,-90,-45][profileStep])
    }
    function reloadMesh() {
        if (!frozen) stateLabel = view.reload(reference, use09)
        if (initialPose && stateLabel === "OK") {
            initialPose=false
            nextProfile()
        }
    }
    function selectMesh(ref, other) {
        let state = view.reload(ref, other)
        if (state !== "OK") {
            alert = tr("Snapshot unavailable", "此快照暂不可用") + "   ·   " + (other ? "V09B" : "V13") + " / " + state
            alertTimer.restart()
            return
        }
        reference = ref
        use09 = other
        stateLabel = state
        alert = ""
    }
    function toggleBranch() { selectMesh(reference, !use09) }
    function auditPose() {
        orbit(-18, 2.45)
        view.look(0, -14, 0)
        view.look(9, -20, 1)
    }
    Timer { id: alertTimer; interval: 3000; onTriggered: root.alert = "" }
    function auditFront() { orbit(0, 2.2) }
    function auditReverse() { orbit(90, 2.2) }
    function auditOblique() {
        orbit(73, 2.2)
        view.look(0, 30, 0)
    }
    function toggleGlobes() {
        if (view.hasGlobes) view.showGlobes = !view.showGlobes
    }
    function toggleWire() { view.wire = !view.wire }
    function nextGuides() { view.guideMode = (view.guideMode + 1) % 3 }
    readonly property bool xray: view.wire && view.guideMode === 1 && view.contactSegments > 0
    function toggleEdges() {
        if (view.cageEdges === 0) return
        view.allEdges = !view.allEdges
        view.wire = true
    }
    function compareViews() { choose(0) }
    readonly property bool showCage: view.cageEdges > 0 && !view.allEdges
    readonly property string layer: !view.wire ? tr("CLAY","白模") :
        showCage ? tr("CONTROL CAGE","控制笼") : tr("FULL MESH","完整网格")
    function orbit(yaw, zoom) { profileStep=-1; view.look(yaw, zoom, 3) }
    function choose(index) {
        switch(index) {
        case 0: selectMesh(!reference, use09); break
        case 1: frozen = !frozen; reloadMesh(); break
        case 2: orbit(0, 1); break
        case 3: orbit(-45, 1); break
        case 4: orbit(-90, 1); break
        case 5: orbit(180, 1); break
        case 6: orbit(0, 2.2); break
        case 7: toggleWire(); break
        case 8: day = !day; break
        case 10: toggleEdges(); break
        case 9: english = !english; break
        }
    }
    Component.onCompleted: {
        if (testing) { x=-12000; y=-12000 }
        reloadMesh()
    }
    Shortcut { sequence: "X"; autoRepeat: false; onActivated: root.toggleGlobes() }
    Shortcut { sequence: "S"; onActivated: root.nextProfile() }
    Timer { interval: 250; running: !root.frozen; repeat: true; onTriggered: root.reloadMesh() }
    Shortcut { sequence: "B"; onActivated: root.toggleBranch() }
    Shortcut { sequence: "G"; onActivated: root.nextGuides() }
    Shortcut { sequence: "W"; onActivated: root.toggleWire() }
    Shortcut { sequence: "Space"; onActivated: root.choose(0) }
    Shortcut { sequence: "A"; onActivated: root.toggleEdges() }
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
                if(m.buttons) {
                    if(m.buttons & Qt.LeftButton) root.profileStep=-1
                    view.look(dx,dy,(m.buttons & Qt.LeftButton) ? 0 : 1)
                }
            }
            onWheel: w => view.look(Math.pow(1.12,w.angleDelta.y/120),0,2)
        }
    }
    Rectangle {
        x: 18; y: 77; color: "#e4202431"; radius: 7
        id: meshBadge
        width: badge.width+24; height: 36
        Text {
            id: badge; anchors.centerIn: parent; font.pixelSize: 13
            color: "#e0e8ff"
            text: root.width<1150 ? root.layer : root.layer + "   ·   " + (view.wire && root.showCage ?
                  view.cageEdges + root.tr(" cage edges"," 控制笼边") :
                  view.quads + root.tr(" quads"," 四边形") +
                  (view.extraTriangles ? "   +   " + view.extraTriangles + root.tr(" triangles"," 三角形") : ""))
        }
    }
    Rectangle {
        x: meshBadge.x + meshBadge.width + 8; y: 77
        width: familyBadge.width + 26; height: 36
        radius: 7
        color: familyMouse.containsMouse ? "#364564" : "#f0212633"
        Text {
            id: familyBadge
            anchors.centerIn: parent
            color: "#d7e4ff"; font.pixelSize: 14; font.bold: true
            text: "B   ·   " + root.family + (root.reference ? root.tr("  Reference", "  母版") : root.tr("  Trial", "  候选"))
        }
        MouseArea { id: familyMouse; anchors.fill: parent; cursorShape: Qt.PointingHandCursor; hoverEnabled: true; onClicked: root.toggleBranch() }
    }
    Rectangle {
        id: preset
        x: meshBadge.x + meshBadge.width + 48 + familyBadge.width
        y: 77; height: 36; radius: 7
        width: presetText.width+22
        color: presetMouse.containsMouse ? "#364564" : "#f0212633"
        Text {
            id: presetText; anchors.centerIn: parent
            color: "#d7e4ff"; font.pixelSize: 14; font.bold: true
            text: "S   ·   " + root.tr("Eye", "眼部") +
                  (root.profileStep<0 ? "" : "  " + [73,90,45][root.profileStep]+"°")
        }
        MouseArea { id: presetMouse; anchors.fill: parent; hoverEnabled: true; cursorShape: Qt.PointingHandCursor; onClicked: root.nextProfile() }
    }
    Rectangle {
        x: preset.x + preset.width + 8; y: 77
        width: globeText.width + 24; height: 36; radius: 7
        visible: view.hasGlobes
        border.width: view.showGlobes || globeMouse.containsMouse ? 1 : 0
        border.color: "#75c2ff"
        color: view.showGlobes ? "#123d64" : globeMouse.containsMouse ? "#364564" : "#f0212633"
        Text {
            id: globeText; anchors.centerIn: parent
            color: view.showGlobes ? "#aaddff" : "#d7e4ff"
            font.pixelSize: 14; font.bold: true
            text: "X   ·   " + (view.showGlobes ? root.tr("Hide globes","隐藏眼球") : root.tr("Globe X-ray","眼球透视"))
        }
        MouseArea { id: globeMouse; anchors.fill: parent; hoverEnabled: true; cursorShape: Qt.PointingHandCursor; onClicked: root.toggleGlobes() }
    }
    Rectangle {
        x: 18; y: 121; visible: root.alert !== ""
        width: alertText.width+26; height: 36; radius: 7; color: "#eb342821"
        Text { id: alertText; anchors.centerIn: parent; color: "#ffc799"; text: root.alert; font.pixelSize: 14 }
    }
    Rectangle {
        anchors.right: parent.right
        anchors.rightMargin: 18
        y: 77
        visible: view.wire
        color: root.xray ? "#f2292412" : "#f0212633"
        radius: 7
        width: keyLegend.width + 26
        height: 36
        border.width: legendMouse.containsMouse || root.xray ? 1 : 0
        border.color: root.xray ? "#ffda4a" : "#91adf8"
        Row {
            id: keyLegend
            anchors.centerIn: parent
            spacing: 12
            Text { color: "#b6c7f3"; font.bold: true; font.pixelSize: 14; text: "G" }
            Text {
                visible: view.guideMode === 0 && view.outerSegments > 0
                color: "#44e6dd"; font.pixelSize: 14
                text: root.tr("━  Upper rim", "━  上睑外缘")
            }
            Text {
                visible: view.guideMode === 0 && view.outerSegments > 0
                color: "#ffae68"; font.pixelSize: 14
                text: root.tr("━  Upper supports", "━  上睑双支撑线")
            }
            Text {
                visible: view.guideMode !== 0 || view.outerSegments === 0
                color: root.xray ? "#ffdd55" : "#e0e8ff"
                font.pixelSize: 14
                font.bold: root.xray
                text: view.guideMode === 0 ? root.tr("No rim data", "无外缘数据") :
                      view.guideMode === 2 ? root.tr("Guides hidden","引导线已隐藏") :
                      !root.xray ? root.tr("No contact data", "无接触线数据") :
                      root.tr("━  X-RAY   ·   Internal contact path","━  透视显示   ·   睑内接触路径")
            }
        }
        MouseArea { id: legendMouse; anchors.fill: parent; hoverEnabled: true; cursorShape: Qt.PointingHandCursor; onClicked: root.nextGuides() }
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
                    root.day ? root.tr("Night","暗色") : root.tr("Day","亮色"),root.english ? "中文" : "EN",
                    root.showCage ? root.tr("Full mesh","完整网格") : root.tr("Control cage","控制笼")]
            Rectangle {
                required property int index
                required property string modelData
                visible: index!==10 || view.cageEdges>0
                width: caption.width + (root.width<1100 ? 12 : 22)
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
        x: 18; anchors.bottom: parent.bottom;
        width: parent.width - controlHint.width - 54; elide: Text.ElideMiddle; anchors.bottomMargin: 12
        color: root.stateLabel==="OK" ? "#c0ceff" : "#ffbd88"
        font.pixelSize: 14
        text: (root.stateLabel!=="OK" ? root.stateLabel : root.reference ? root.tr("REFERENCE","对照") :
                root.frozen ? root.tr("PAUSED","暂停") : "LIVE") + "    /    " + view.revision +
                "    ·    " + view.vertices + root.tr(" vertices"," 顶点") +
                "    ·    " + root.layer
    }
    Text {
        id: controlHint
        anchors.right: parent.right; anchors.rightMargin: 20; anchors.bottom: parent.bottom; anchors.bottomMargin: 12
        color: "#bbbfcf"; font.pixelSize: 14
        text: (root.width < 1220 ? "" : root.tr("LMB orbit   RMB pan    ", "左键旋转    右键平移    ")) +
              root.tr("X globes    S eye angles   W clay / wire   A cage / full   G guides   B branch   Space compare", "X 眼球透视    S 眼部侧视    W 白模 / 布线    A 控制笼 / 完整    G 引导线    B 切换分支    空格对照")
    }
}
