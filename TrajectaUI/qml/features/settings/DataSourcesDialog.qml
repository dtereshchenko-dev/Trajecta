pragma ComponentBehavior: Bound
import QtQuick
import QtQuick.Controls.Basic
import QtQuick.Layouts
import TrajectaUI

BaseDialog {
    id: dialog
    required property DataSourcesModel sources
    title: qsTr("Data sources")
    acceptText: qsTr("Close")
    width: Math.min(650, parent ? parent.width - 40 : 650)
    height: Math.min(730, parent ? parent.height - 40 : 730)
    function sourceGroup(id) {
        if (id === "planetary" || id === "asteroids") return qsTr("Ephemerides")
        if (id === "observatories" || id === "radar") return qsTr("Observatories")
        if (id.indexOf("earth_pck_") === 0 || id === "c04" || id === "delta_t") return qsTr("Earth orientation and time")
        if (id === "weights" || id.indexOf("debias_") === 0) return qsTr("Astrometric weights and corrections")
        return qsTr("Other data")
    }
    BaseDialog {
        id: removePlanetaryDialog
        property int version: 0
        title: qsTr("Remove DE%1").arg(version)
        acceptText: qsTr("Remove")
        cancelText: qsTr("Cancel")
        contentItem: CustomText {
            text: qsTr("Remove the downloaded DE%1 file?").arg(removePlanetaryDialog.version)
            wrapMode: Text.Wrap
            elide: Text.ElideNone
        }
        onAccepted: {
            if (dialog.sources.planetaryDownload.selectedVersion === version)
                dialog.sources.planetaryDownload.removeSelected()
        }
    }
    onAboutToShow: sources.refresh()
    contentItem: ColumnLayout {
        spacing: 8
        RowLayout {
            Layout.fillWidth: true
            CustomText {
                text: dialog.sources.checking ? qsTr("Checking sources...") : qsTr("Runtime data")
                secondary: true
                font.pixelSize: 11
                Layout.fillWidth: true
            }
            CustomButton { iconName: "rotate-ccw"; flat: true; accessibleLabel: qsTr("Check again"); enabled: !dialog.sources.checking && !dialog.sources.updatesChecking; onClicked: { dialog.sources.refresh(); dialog.sources.checkUpdates() } }
        }
        CustomText {
            visible: dialog.sources.restartRequired
            text: qsTr("Data files changed. Restart the application to reload cached sources.")
            color: AppTheme.amber
            font.pixelSize: 10
            wrapMode: Text.Wrap
            elide: Text.ElideNone
            Layout.fillWidth: true
        }
        Flickable {
            id: sourceList
            objectName: "data-sources-list"
            Layout.fillWidth: true
            Layout.fillHeight: true
            clip: true
            contentWidth: width
            contentHeight: sourceContent.implicitHeight
            interactive: true
            flickableDirection: Flickable.VerticalFlick
            boundsBehavior: Flickable.StopAtBounds
            ScrollBar.vertical: CustomScrollBar {
                policy: ScrollBar.AlwaysOn
            }
            ColumnLayout {
                id: sourceContent
                width: Math.max(0, sourceList.width - 16)
                spacing: 0
                Repeater {
                    model: dialog.sources.entries
                    delegate: ColumnLayout {
                        id: row
                        required property var modelData
                        required property int index
                        readonly property bool pck: row.modelData.id.indexOf("earth_pck_") === 0
                        readonly property string groupName: dialog.sourceGroup(row.modelData.id)
                        readonly property bool firstInGroup: index === 0 || groupName !== dialog.sourceGroup((dialog.sources.entries[index - 1] || {}).id || "")
                        readonly property var updateState: (pck ? dialog.sources.earthPckUpdate.states[row.modelData.id] : dialog.sources.observatoryUpdate.states[row.modelData.id]) || ({})
                        Layout.fillWidth: true
                        spacing: 4
                        CustomText {
                            visible: row.firstInGroup
                            text: row.groupName
                            color: AppTheme.accent
                            font.pixelSize: 12
                            font.weight: Font.DemiBold
                            Layout.fillWidth: true
                            Layout.topMargin: row.index === 0 ? 8 : 20
                            Layout.bottomMargin: 2
                        }
                        RowLayout {
                            Layout.fillWidth: true
                            Layout.topMargin: 12
                            CustomText {
                                objectName: row.modelData.id === "planetary" ? "planetary-ephemeris-title" : ""
                                text: row.modelData.id === "planetary" && dialog.sources.planetaryDownload.activeVersion > 0
                                      ? qsTr("%1 - DE%2").arg(row.modelData.title).arg(dialog.sources.planetaryDownload.activeVersion)
                                      : row.modelData.title
                                font.pixelSize: 12
                                font.weight: Font.DemiBold
                                Layout.fillWidth: true
                                elide: Text.ElideRight
                            }
                            CustomText { text: row.modelData.status; color: row.modelData.valid && row.modelData.onDisk ? AppTheme.accent : AppTheme.amber; font.pixelSize: 10 }
                        }
                        CustomText { text: row.modelData.detail; secondary: true; font.pixelSize: 10; wrapMode: Text.Wrap; elide: Text.ElideNone; Layout.fillWidth: true }
                        CustomText { text: row.modelData.impact; secondary: true; font.pixelSize: 10; wrapMode: Text.Wrap; elide: Text.ElideNone; Layout.fillWidth: true }
                        RowLayout {
                            visible: row.modelData.id === "planetary"
                            Layout.fillWidth: true
                            Layout.topMargin: 5
                            CustomText {
                                text: dialog.sources.planetaryDownload.running
                                      ? qsTr("Preparing DE%1").arg(dialog.sources.planetaryDownload.targetVersion)
                                      : dialog.sources.planetaryDownload.pending
                                      ? qsTr("DE%1 ready after restart").arg(dialog.sources.planetaryDownload.targetVersion)
                                      : dialog.sources.planetaryDownload.selectedAvailable
                                        ? qsTr("Available")
                                        : dialog.sources.planetaryDownload.selectedVersion === 441
                                          ? qsTr("Not installed - download 2.6 GiB")
                                          : qsTr("Not installed - download 98 MiB")
                                secondary: true
                                font.pixelSize: 11
                                Layout.fillWidth: true
                            }
                            CustomComboBox {
                                objectName: "planetary-version"
                                model: ["DE440", "DE441"]
                                currentIndex: dialog.sources.planetaryDownload.selectedVersion === 441 ? 1 : 0
                                enabled: !dialog.sources.checking && !dialog.sources.planetaryDownload.running
                                Accessible.name: qsTr("Planetary ephemeris")
                                onActivated: dialog.sources.planetaryDownload.selectedVersion = currentIndex === 1 ? 441 : 440
                            }
                            CustomButton {
                                objectName: "apply-planetary-version"
                                enabled: !dialog.sources.checking && !dialog.sources.planetaryDownload.running &&
                                         dialog.sources.planetaryDownload.selectedVersion !== (dialog.sources.planetaryDownload.pending
                                           ? dialog.sources.planetaryDownload.targetVersion : dialog.sources.planetaryDownload.activeVersion)
                                text: dialog.sources.planetaryDownload.selectedAvailable ? qsTr("Apply") : qsTr("Download")
                                primary: !dialog.sources.planetaryDownload.selectedAvailable
                                onClicked: dialog.sources.planetaryDownload.applySelection()
                            }
                            CustomButton {
                                objectName: "remove-planetary-version"
                                visible: dialog.sources.planetaryDownload.selectedRemovable
                                enabled: !dialog.sources.checking
                                text: qsTr("Remove")
                                onClicked: {
                                    removePlanetaryDialog.version = dialog.sources.planetaryDownload.selectedVersion
                                    removePlanetaryDialog.open()
                                }
                            }
                        }
                        RowLayout {
                            visible: row.modelData.id === "planetary" && dialog.sources.planetaryDownload.running
                            Layout.fillWidth: true
                            CustomProgressBar { value: dialog.sources.planetaryDownload.progress; Layout.fillWidth: true }
                            CustomButton { text: qsTr("Cancel"); onClicked: dialog.sources.planetaryDownload.cancel() }
                        }
                        CustomText {
                            visible: row.modelData.id === "planetary" && dialog.sources.planetaryDownload.message.length > 0
                            text: dialog.sources.planetaryDownload.message
                            secondary: true
                            font.pixelSize: 10
                            wrapMode: Text.Wrap
                            elide: Text.ElideNone
                            Layout.fillWidth: true
                        }
                        RowLayout {
                            visible: !!row.updateState.available || !!row.updateState.checking || !!row.updateState.downloading
                            Layout.fillWidth: true
                            Layout.topMargin: visible ? 5 : 0
                            CustomButton {
                                objectName: "update-source-" + row.modelData.id
                                visible: !!row.updateState.available && !row.updateState.downloading
                                enabled: !dialog.sources.checking
                                text: qsTr("Update")
                                iconName: "download"
                                primary: true
                                onClicked: row.pck ? dialog.sources.earthPckUpdate.install(row.modelData.id) : dialog.sources.observatoryUpdate.install(row.modelData.id)
                            }
                            CustomText { visible: !!row.updateState.checking; text: qsTr("Checking for updates..."); secondary: true; font.pixelSize: 10 }
                            CustomText { visible: !!row.updateState.downloading; text: qsTr("Downloading..."); secondary: true; font.pixelSize: 10 }
                        }
                        CustomText {
                            visible: !!row.updateState.message
                            text: row.updateState.message || ""
                            secondary: true
                            font.pixelSize: 10
                            wrapMode: Text.Wrap
                            elide: Text.ElideNone
                            Layout.fillWidth: true
                        }
                        RowLayout {
                            visible: row.modelData.id === "asteroids" && (dialog.sources.sb441Download.running || !row.modelData.onDisk || (!row.modelData.active && !row.modelData.valid))
                            Layout.fillWidth: true
                            Layout.topMargin: visible ? 5 : 0
                            CustomButton {
                                objectName: "download-sb441"
                                visible: !dialog.sources.sb441Download.running
                                enabled: !dialog.sources.checking
                                text: qsTr("Download SB441 (616 MiB)")
                                iconName: "download"
                                primary: true
                                onClicked: dialog.sources.sb441Download.start()
                            }
                            CustomProgressBar { visible: dialog.sources.sb441Download.running; value: dialog.sources.sb441Download.progress; Layout.fillWidth: true }
                            CustomButton { visible: dialog.sources.sb441Download.running; text: qsTr("Cancel"); onClicked: dialog.sources.sb441Download.cancel() }
                        }
                        CustomText {
                            visible: row.modelData.id === "asteroids" && dialog.sources.sb441Download.message.length > 0
                            text: dialog.sources.sb441Download.message
                            secondary: true
                            font.pixelSize: 10
                            wrapMode: Text.Wrap
                            elide: Text.ElideNone
                            Layout.fillWidth: true
                        }
                        Rectangle { Layout.fillWidth: true; Layout.topMargin: 12; implicitHeight: 1; color: AppTheme.line }
                    }
                }
            }
        }
    }
}
