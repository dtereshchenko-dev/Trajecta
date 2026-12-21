pragma ComponentBehavior: Bound
import QtQuick
import QtQuick.Layouts
import TrajectaUI
import "../../shared/UI.js" as UI

ColumnLayout {
    id: table
    objectName: "cartesian-state-table"
    required property var values
    required property var sigmas
    required property string epoch
    property bool centered: false
    spacing: 12
    SectionHeading {
        title: qsTr("State vector")
        detail: qsTr("Fit epoch: %1 MJD TDB").arg(table.epoch)
        Layout.fillWidth: true
    }
    ParameterTable {
        Layout.fillWidth: true
        rowPrefix: "state"
        parameterTitle: qsTr("Component")
        showSigma: true
        rows: table.values.map((value, index) => ({
            label: ["X", "Y", "Z", "Vx", "Vy", "Vz"][index],
            value: table.centered ? UI.fullPrecision(value) : UI.number(value, 13),
            sigma: UI.sigma(table.sigmas[index]),
            unit: table.centered ? (index < 3 ? "km" : "km/s") : (index < 3 ? "AU" : "AU/day")
        }))
    }
}
