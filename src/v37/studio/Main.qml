import QtQuick
import QtQuick.Window
import "../asr" as Asr
Window {
 visible: true; title: "ASR Studio   ·   AOEM    /    V14.37    ·    Qt 6   ·   Vulkan"
 width: Math.min(1580,Screen.desktopAvailableWidth-40); height: Math.min(1000,Screen.desktopAvailableHeight-70)
 minimumWidth: 1210; minimumHeight: 760; color:"#17181d"
 Asr.Editor { anchors.fill: parent; assetDirectory: assetRoot }
}
