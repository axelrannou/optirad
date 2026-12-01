#pragma once

#include "IPanel.hpp"
#include "../AppState.hpp"
#include "DoseColors.hpp"
#include "core/workflow/PlanAnalysis.hpp"
#include <string>
#include <vector>

namespace optirad {

/// DVH panel: displays DVH curves for the selected dose map.
/// Supports comparison overlay when a second dose is selected.
class DVHPanel : public IPanel {
public:
    DVHPanel(GuiAppState& state);

    std::string getName() const override { return "DVH"; }
    void update() override {}
    void render() override;

private:
    GuiAppState& m_state;

    // Primary dose DVH
    std::vector<StructureDoseStats> m_stats;
    std::vector<DVHCurveData> m_dvhCurves;

    // Comparison dose DVH
    std::vector<StructureDoseStats> m_compareStats;
    std::vector<DVHCurveData> m_compareDvhCurves;

    // State tracking
    int m_doseVersion = -1;
    // Structures can arrive after the dose (staged DICOM import); track the
    // structure set so the DVH recomputes when they show up.
    const StructureSet* m_structSet = nullptr;
    float m_dvhMaxDose = 80.0f;

    // Per-structure visibility (int to avoid vector<bool> proxy)
    std::vector<int> m_curveVisible;

    // Interactive view window (data coordinates). Reset to the full data
    // range on recompute or double-click; mouse wheel zooms, drag pans.
    float m_xMin = 0.0f, m_xMax = 1.0f;   // dose [Gy]
    float m_yMin = 0.0f, m_yMax = 100.0f; // volume [%]
    int m_hoveredIdx = -1;                // hovered primary curve index (-1: none)
    int m_hoveredCmpIdx = -1;             // hovered comparison curve index
    std::string m_hoveredName;            // structure of the hovered curve;
                                          // its counterpart in the other dose
                                          // is highlighted too
    bool m_panning = false;               // left-drag pans the view

    void recompute();
    void resetView();
    void renderDVH();
};

} // namespace optirad
