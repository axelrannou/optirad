#pragma once

#include "IPanel.hpp"
#include "../AppState.hpp"
#include "DoseColors.hpp"
#include "core/workflow/PlanAnalysis.hpp"
#include <string>
#include <vector>

namespace optirad {

/// One plan-quality column of the Dose Statistics table.
struct DoseStatsQualityColumn {
    const char* header;
    const char* valueFmt;   // printf format for the value
    double value;
};

/// Header of the integral-dose column. Named because the provenance tag and the cross-convention
/// diff suppression below are keyed to *that column specifically*; matching it by position (`q == 1`)
/// would silently move both the moment this list is reordered, with no compile error to catch it.
inline constexpr const char* kIntegralDoseColumnHeader = "ID (Gy*cm3)";

/// Header of the per-structure reason column. Kept out of `doseStatsQualityColumns` because that
/// list is (header, format, double) and a reason is a string — see `doseStatsNoteCell`.
inline constexpr const char* kNoteColumnHeader = "Note";

/// The plan-quality columns in table order, for one structure.
///
/// This is a pure function rather than inline ImGui calls on purpose: the column↔field mapping is
/// the part most likely to be silently mis-wired (a DSC printed under "R50" looks perfectly
/// plausible), and it has to be assertable without driving an ImGui frame. The table renders
/// straight from this list, and `test_panel_layout.cpp` pins both the header order and that each
/// header carries its own field.
///
/// Values are geometric descriptors computed on estimated, not commissioned, beam data: reporting
/// only, no clinical interpretation. Vol and integral dose apply to every structure; the four
/// indices are target-only and stay 0 elsewhere (rendered as "-").
inline std::vector<DoseStatsQualityColumn> doseStatsQualityColumns(const StructureDoseStats& s) {
    return {
        {"Vol (cm3)",    "%.2f", s.volumeCm3},
        {kIntegralDoseColumnHeader, "%.1f", s.integralDoseGyCm3},
        {"PaddickCI",    "%.3f", s.paddickCI},
        {"R50",          "%.3f", s.r50},
        {"GI",           "%.3f", s.gradientIndex},
        {"DSC",          "%.3f", s.doseGradientScore},
    };
}

/// The per-structure "why are there no indices" cell, or empty when the indices are usable.
///
/// The numeric columns above cannot carry this case: when the dose grid cannot resolve a thin
/// target, PaddickCI/R50/GI/DSC are all legitimately 0 and render as "-", which is exactly what an
/// organ-at-risk renders. The reason travels in `StructureDoseStats::indicesUnavailableReason`, and
/// the CLI and both CSVs already print it. The table had no column for it, so in the mixed case —
/// one measurable target and one unmeasurable — the aggregate is valid with an empty note, the
/// aggregate-level note row stays blank, and the thin target's reason reached no GUI surface at all.
/// A reader then sees four dashes and concludes "not a target", not "not measurable on this grid".
inline std::string doseStatsNoteCell(const StructureDoseStats& s) {
    return s.indicesUnavailableReason;
}

/// Dose statistics panel: shows analysis for imported or computed dose maps.
/// Supports comparison of two dose maps side-by-side.
class DoseStatsPanel : public IPanel {
public:
    /// csvIcon: texture id of a white CSV-icon mask, tinted per theme at draw time.
    explicit DoseStatsPanel(GuiAppState& state, unsigned int csvIcon = 0);

    std::string getName() const override { return "Dose Statistics"; }
    void update() override {}
    void render() override;

    /// Public only so the destructive-open ordering is testable: the sibling plan-quality file must
    /// be opened and verified BEFORE the per-structure file is truncated. `std::ofstream`'s
    /// constructor truncates, so the wrong order destroys a previous good export and then bails out
    /// on the failed sibling, leaving a header-only per-structure CSV. Nothing calls this from
    /// outside the panel; `render()`'s export button does.
    void exportStatsCSV();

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
    void renderPlanQuality();
    void renderCompareSelector();

    // Course-level aggregate of the selected dose, recomputed with m_stats.
    PlanQualityIndices m_quality;
};

} // namespace optirad
