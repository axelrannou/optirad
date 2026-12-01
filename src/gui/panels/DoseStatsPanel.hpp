#pragma once

#include "IPanel.hpp"
#include "../AppState.hpp"
#include "DoseColors.hpp"
#include "core/workflow/PlanAnalysis.hpp"
#include <string>
#include <vector>

namespace optirad {

/// Dose statistics panel: shows analysis for imported or computed dose maps.
/// Supports comparison of two dose maps side-by-side.
class DoseStatsPanel : public IPanel {
public:
    /// csvIcon: texture id of a white CSV-icon mask, tinted per theme at draw time.
    explicit DoseStatsPanel(GuiAppState& state, unsigned int csvIcon = 0);

    std::string getName() const override { return "Dose Statistics"; }
    void update() override {}
    void render() override;

private:
    GuiAppState& m_state;

    // Primary dose stats
    std::vector<StructureDoseStats> m_stats;

    // Comparison dose stats
    std::vector<StructureDoseStats> m_compareStats;

    // State tracking for auto-refresh
    int m_doseVersion = -1;
    const StructureSet* m_structSet = nullptr;

    // CSV export icon (drawn in the window's tab/title bar)
    unsigned int m_csvIcon;

    void computeStats();
    void renderTabBarExportButton();
    void renderStatsTable();
    void renderCompareSelector();
    void exportStatsCSV();
};

} // namespace optirad
