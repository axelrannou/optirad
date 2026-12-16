#include "DoseStatsPanel.hpp"
#include "../Theme.hpp"
#include "../Layout.hpp"
#include "DoseStatsCsv.hpp"
#include "utils/Logger.hpp"
#include <cstring>
#include <imgui.h>
#include <imgui_internal.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <string>

#ifndef OPTIRAD_DATA_DIR
#define OPTIRAD_DATA_DIR "."
#endif

namespace optirad {

namespace {

bool isTabBarButtonHovered(ImGuiWindow* window, const ImVec2& min, const ImVec2& max) {
    ImGuiContext& g = *ImGui::GetCurrentContext();
    if (window->DockNode && window->DockNode->VisibleWindow != window) return false;
    ImGuiWindow* hovered = g.HoveredWindow;
    bool windowIsHovered = hovered == window;
    if (!windowIsHovered && window->DockNode && hovered && hovered->DockNodeAsHost) {
        windowIsHovered = ImGui::DockNodeGetRootNode(window->DockNode) == hovered->DockNodeAsHost;
    }
    if (!windowIsHovered || ImGui::IsPopupOpen(
            "##none", ImGuiPopupFlags_AnyPopupId | ImGuiPopupFlags_AnyPopupLevel))
        return false;
    const ImVec2 mouse = ImGui::GetMousePos();
    return mouse.x >= min.x && mouse.x < max.x && mouse.y >= min.y && mouse.y < max.y;
}

void consumeTabBarButtonClick(ImGuiWindow* window) {
    ImGuiContext& g = *ImGui::GetCurrentContext();
    if (g.ActiveId == window->MoveId) ImGui::ClearActiveID();
    if (g.MovingWindow &&
        g.MovingWindow->RootWindowDockTree == window->RootWindowDockTree)
        g.MovingWindow = nullptr;
}

} // namespace

DoseStatsPanel::DoseStatsPanel(GuiAppState& state, unsigned int csvIcon)
    : m_state(state), m_csvIcon(csvIcon) {}

// CSV export icon button drawn into the window's tab bar (docked windows) or
// title bar (floating), mirroring DeliveryPanel::renderTabBarQuickControls.
void DoseStatsPanel::renderTabBarExportButton() {
    if (!m_csvIcon) return;

    ImGuiWindow* win = ImGui::GetCurrentWindow();
    const ImVec2 wpos = win->Pos;
    const ImVec2 wsize = win->Size;
    const float barH = ImGui::GetFrameHeight();
    const float titleH = win->TitleBarHeight;
    float y1, y2;
    if (titleH > 0.0f) {
        y1 = wpos.y + 1.0f;
        y2 = wpos.y + titleH - 1.0f;
    } else {
        y1 = wpos.y - barH + 1.0f;
        y2 = wpos.y - 1.0f;
    }
    if (y2 - y1 < 8.0f) return;

    auto* dl = ImGui::GetForegroundDrawList();
    const float s = barH - 6.0f;
    const float yc = (y1 + y2) * 0.5f;

    // One slot at the right end, keeping clear of the window close button.
    const ImVec2 a(wpos.x + wsize.x - s - barH - 6.0f, yc - s * 0.5f);
    const ImVec2 b(a.x + s, a.y + s);

    const bool hover = isTabBarButtonHovered(win, a, b);

    if (hover)
        dl->AddRectFilled(a, b, ImGui::GetColorU32(ImGuiCol_HeaderHovered), 3.0f);

    // The icon is loaded as a white mask; tint it with the theme text color
    // so it matches the tab/title bar text in both themes.
    dl->AddImage(reinterpret_cast<ImTextureID>(
                     static_cast<unsigned long long>(m_csvIcon)),
                 {a.x + 1.0f, a.y + 1.0f}, {b.x - 1.0f, b.y - 1.0f},
                 ImVec2(0, 0), ImVec2(1, 1),
                 ImGui::GetColorU32(ImGuiCol_Text));

    if (hover && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) {
        exportStatsCSV();
        consumeTabBarButtonClick(win);
    }
}

void DoseStatsPanel::computeStats() {
    m_stats.clear();
    m_compareStats.clear();
    m_quality = PlanQualityIndices{};

    auto& dm = m_state.doseStore;
    int selIdx = dm.getSelectedIdx();
    auto* sel = dm.getSelected();
    if (!sel || !sel->dose || !sel->grid || !m_state.patientData) return;

    // Primary dose stats (cached in GuiAppState)
    const bool rxAssumed =
        !(m_state.plan && m_state.plan->getPrescribedDose() > 0);
    double rxDose = rxAssumed ? PlanQualityIndices::kDefaultPrescriptionGy
                              : m_state.plan->getPrescribedDose();
    m_stats = m_state.getOrComputeStats(selIdx, *m_state.patientData, rxDose);

    // Comparison dose stats (also cached)
    int cmpIdx = dm.getCompareIdx();
    auto* cmp = dm.getCompare();
    if (cmp && cmp->dose && cmp->grid) {
        m_compareStats = m_state.getOrComputeStats(cmpIdx, *m_state.patientData, rxDose);
    }

    m_quality = PlanAnalysis::computePlanQualityIndices(m_stats, rxDose, rxAssumed);
}

void DoseStatsPanel::render() {
    if (!m_visible) return;

    ImGui::Begin("Dose Statistics", &m_visible, ImGuiWindowFlags_HorizontalScrollbar);

    if (!m_state.doseAvailable()) {
        ImGui::TextDisabled("No dose data available.");
        ImGui::End();
        return;
    }

    // Auto-refresh when the dose set changes or structures arrive late
    // (the staged import adds the dose before the structure set exists).
    int currentVersion = m_state.doseStore.version();
    const StructureSet* ss =
        m_state.patientData ? m_state.patientData->getStructureSet() : nullptr;
    if (currentVersion != m_doseVersion || ss != m_structSet) {
        computeStats();
        m_doseVersion = currentVersion;
        m_structSet = ss;
    }

    // Comparison selector
    if (m_state.doseStore.count() >= 2) {
        renderCompareSelector();
    }

    // Export lives as an icon button in the window's tab/title bar.
    renderTabBarExportButton();

    ImGui::Spacing();

    renderStatsTable();

    ImGui::Spacing();
    renderPlanQuality();

    ImGui::End();
}

// Course-level plan-quality block. These are geometric descriptors computed on estimated, not
// commissioned, beam data: reporting only, with no clinical interpretation.
void DoseStatsPanel::renderPlanQuality() {
    ImGui::Separator();
    ImGui::TextUnformatted("Plan quality indices");
    ImGui::SameLine();
    // ASCII only: the app's sole font is ProggyClean via AddFontDefault, which has no U+2014 and
    // renders it as '?'. An em dash here would turn the sentence that exists to stop a reader
    // treating these numbers as clinical into "estimated dose ? not clinical".
    // `RenderedGuiStrings.AreAsciiOnly` (tests/gui) enforces this for every ImGui call in src/gui.
    ImGui::TextDisabled("(geometric descriptors on estimated dose - not clinical)");

    if (!m_quality.valid) {
        // The specific reason from computePlanQualityIndices, not a hardcoded generic: a target
        // whose indices were zeroed because the dose grid cannot resolve it does HAVE indices, and
        // "needs one target with indices" sends the reader looking for a missing structure.
        ImGui::TextDisabled("Unavailable: %s",
                            m_quality.note.empty()
                                ? "needs one target with indices and exactly one body convention "
                                  "(imported EXTERNAL or generated BODY, not both)"
                                : m_quality.note.c_str());
        return;
    }
    const auto& q = m_quality;
    if (ImGui::BeginTable("PlanQualityTable", 2,
                          ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                              layout::contentTableFlags)) {
        ImGui::TableSetupColumn("Quantity");
        ImGui::TableSetupColumn("Value");
        ImGui::TableHeadersRow();

        auto row = [&](const char* label, const char* fmt, double v) {
            ImGui::TableNextRow();
            ImGui::TableSetColumnIndex(0);
            ImGui::TextUnformatted(label);
            ImGui::TableSetColumnIndex(1);
            ImGui::Text(fmt, v);
        };
        auto textRow = [&](const char* label, const std::string& v) {
            ImGui::TableNextRow();
            ImGui::TableSetColumnIndex(0);
            ImGui::TextUnformatted(label);
            ImGui::TableSetColumnIndex(1);
            ImGui::Text("%s", v.c_str());
        };

        textRow("Target", q.targetName);
        textRow("Body", q.bodyName + " [" + q.bodySource + "]");
        textRow("Target well covered",
                q.targetWellCovered ? "yes"
                                    : "NO - largest target used as fallback");
        // The prescription is the divisor of every index below, so an assumed one must not render
        // like a stated one. Kept as a text row rather than a numeric one precisely so the
        // annotation cannot be dropped by a future "make it a number" refactor.
        {
            ImGui::TableNextRow();
            ImGui::TableSetColumnIndex(0);
            ImGui::TextUnformatted("Prescription (Gy)");
            ImGui::TableSetColumnIndex(1);
            if (q.prescriptionIsFallback) {
                // ASCII and semicolon on purpose: see the font note above `renderPlanQuality`.
                ImGui::Text("%.2f  (assumed; plan carries no prescription)",
                            q.prescribedDoseGy);
            } else {
                ImGui::Text("%.2f", q.prescribedDoseGy);
            }
        }
        row("Target volume (cm3)", "%.2f", q.targetVolumeCm3);
        row("Body volume (cm3)", "%.2f", q.bodyVolumeCm3);
        row("Integral dose (Gy*cm3)", "%.1f", q.integralDoseGyCm3);
        row("Mean body dose (Gy)", "%.2f", q.meanBodyDoseGy);
        row("V_RI (cm3)", "%.2f", q.referenceIsoDoseVolumeCm3);
        row("V_50% (cm3)", "%.2f", q.halfRefIsoDoseVolumeCm3);
        row("CI coverage ratio", "%.3f", q.conformityIndex);
        row("HI", "%.3f", q.homogeneityIndex);
        row("Paddick CI", "%.3f", q.paddickCI);
        row("R50", "%.3f", q.r50);
        row("Gradient index", "%.3f", q.gradientIndex);
        row("DSC", "%.3f", q.doseGradientScore);
        ImGui::EndTable();
    }
    if (q.bodySource == "generated-body") {
        ImGui::TextWrapped(
            "Integral dose is integrated over the auto-generated BODY, whose flood-fill closes "
            "internal cavities (lung air, airways) into the envelope while the -300 HU threshold "
            "and largest-connected-component filter drop low-density tissue an imported contour "
            "keeps. The two envelopes differ in both directions, so this number is NOT comparable "
            "with one measured on an imported EXTERNAL contour; do not compare or pool them.");
    }
}

void DoseStatsPanel::exportStatsCSV() {
    namespace fs = std::filesystem;

    if (m_stats.empty() || !m_state.patientData) {
        Logger::error("DoseStats CSV export: no statistics available");
        return;
    }

    auto* sel = m_state.doseStore.getSelected();
    std::string doseName = sel ? sel->name : "Dose";

    std::string patientID;
    if (auto* patient = m_state.patientData->getPatient()) patientID = patient->getID();
    if (patientID.empty()) patientID = "UnknownPatient";

    const std::string outDir =
        (!m_state.exportDir.empty()) ? m_state.exportDir : (OPTIRAD_DATA_DIR "/export");
    if (!fs::exists(outDir)) {
        std::error_code ec;
        if (!fs::create_directories(outDir, ec)) {
            Logger::error("DoseStats CSV export: cannot create output directory: " + outDir
                          + " (" + ec.message() + ")");
            return;
        }
    }

    const std::string filename =
        (fs::path(outDir) / ("DoseStats_" + sanitizeFilename(patientID) + "_" +
                              sanitizeFilename(doseName) + ".csv")).string();
    // Course-level aggregate in a sibling file: the per-structure table below has a fixed column
    // count, and key/value rows appended to it would make the whole export unparseable.
    const std::string qualityFilename = planQualityCsvPath(filename);

    // The sibling is opened and verified FIRST, for the same reason `PatientPanel`'s export does:
    // `std::ofstream`'s constructor truncates, so opening the per-structure file before the sibling
    // was known to be writable destroyed the previous good export and then bailed out on the failed
    // sibling. With this order a failed sibling leaves both files exactly as they were.
    std::ofstream qf(qualityFilename);
    if (!qf) {
        Logger::error("DoseStats CSV export: cannot open plan-quality file for writing: "
                      + qualityFilename);
        return;
    }
    std::ofstream f(filename);
    if (!f) {
        Logger::error("DoseStats CSV export: cannot open file for writing: " + filename);
        return;
    }

    writeDoseStatsCsvHeader(f);
    writeDoseStatsCsvRows(f, doseName, m_stats);
    f.close();

    writePlanQualityCsvHeader(qf);
    writePlanQualityCsvRow(qf, doseName, m_quality);

    Logger::info("DoseStats CSV export: written to " + filename);
}

void DoseStatsPanel::renderCompareSelector() {
    auto& dm = m_state.doseStore;
    int selIdx = dm.getSelectedIdx();
    int cmpIdx = dm.getCompareIdx();

    // Build label for current comparison selection
    const char* currentLabel = "None";
    std::string cmpLabel;
    if (cmpIdx >= 0) {
        auto* entry = dm.getEntry(cmpIdx);
        if (entry) {
            cmpLabel = entry->name;
            currentLabel = cmpLabel.c_str();
        }
    }

    ImGui::Text("Compare with:");
    float selectorWidth = layout::comboWidth("None");
    for (const auto& entry : dm.getEntries())
        selectorWidth = std::max(selectorWidth, layout::comboWidth(entry.name.c_str()));
    layout::sameLineIfFits(selectorWidth);
    ImGui::SetNextItemWidth(selectorWidth);
    if (ImGui::BeginCombo("##CompareSelect", currentLabel)) {
        // "None" option
        if (ImGui::Selectable("None", cmpIdx < 0)) {
            dm.setCompare(-1);
        }
        // All doses except the selected one
        for (int i = 0; i < dm.count(); ++i) {
            if (i == selIdx) continue;
            auto* entry = dm.getEntry(i);
            if (!entry) continue;
            bool isSelected = (i == cmpIdx);
            if (ImGui::Selectable(entry->name.c_str(), isSelected)) {
                dm.setCompare(i);
            }
            if (isSelected) ImGui::SetItemDefaultFocus();
        }
        ImGui::EndCombo();
    }
}

void DoseStatsPanel::renderStatsTable() {
    if (m_stats.empty()) {
        ImGui::TextDisabled("No statistics available.");
        return;
    }

    const auto& kColors = DoseColors::kColors;
    constexpr int kNumColors = DoseColors::kNumColors;

    bool hasComparison = !m_compareStats.empty();

    // Build a map from structure name to comparison stats for easy lookup
    auto findCompare = [&](const std::string& name) -> const StructureDoseStats* {
        for (const auto& cs : m_compareStats) {
            if (cs.name == name) return &cs;
        }
        return nullptr;
    };

    // Helper: render a colored diff value
    // For most structures: green = negative/better (lower dose), red = positive/worse (higher dose)
    // For target structures (PTV/GTV/CTV): inverted logic (higher dose is better)
    auto renderDiff = [](double primary, double compare, const char* fmt, const std::string& structName) {
        double diff = primary - compare;
        if (std::abs(diff) < 1e-6) {
            ImGui::TextDisabled("=");
        } else {
            const auto& tc = getThemeColors();
            // Check if this is a target structure (PTV, GTV, CTV)
            bool isTarget = (structName.find("PTV") != std::string::npos ||
                           structName.find("GTV") != std::string::npos ||
                           structName.find("CTV") != std::string::npos);
            
            // For targets: positive diff is good (green), negative is bad (red)
            // For OARs: negative diff is good (green), positive is bad (red)
            ImVec4 color;
            if (isTarget) {
                color = diff > 0 ? tc.passText : tc.failText;
            } else {
                color = diff > 0 ? tc.failText : tc.passText;
            }
            
            char buf[64];
            snprintf(buf, sizeof(buf), fmt, diff);
            ImGui::TextColored(color, "%s", buf);
        }
    };

    // 16 established columns (Structure, Voxels, Coverage, Min, Max, Mean, D2, D5, D95, D98,
    // V20, V40, V50, V60, CI, HI) plus the plan-quality family and the per-structure reason.
    // Derived, not hand-counted, so the declared count cannot drift from the TableSetupColumn
    // calls below. The +1 is the Note column, which is not in qualityColumns (it is a string).
    const auto qualityColumns = doseStatsQualityColumns(StructureDoseStats{});
    const int numCols = 16 + static_cast<int>(qualityColumns.size()) + 1;

    layout::pushDenseTable();
    if (ImGui::BeginTable("DoseStatsTable", numCols,
            ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg | layout::contentTableFlags |
            ImGuiTableFlags_ScrollY | ImGuiTableFlags_Hideable)) {

        ImGui::TableSetupScrollFreeze(0, 1);
        ImGui::TableSetupColumn("Structure");
        // Secondary info: hidden by default, toggle via the header menu.
        ImGui::TableSetupColumn("Voxels", ImGuiTableColumnFlags_DefaultHide);
        ImGui::TableSetupColumn("Coverage (%)", ImGuiTableColumnFlags_DefaultHide);
        ImGui::TableSetupColumn("Min (Gy)");
        ImGui::TableSetupColumn("Max (Gy)");
        ImGui::TableSetupColumn("Mean (Gy)");
        ImGui::TableSetupColumn("D2% (Gy)");
        ImGui::TableSetupColumn("D5% (Gy)");
        ImGui::TableSetupColumn("D95% (Gy)");
        ImGui::TableSetupColumn("D98% (Gy)");
        ImGui::TableSetupColumn("V20Gy (%)");
        ImGui::TableSetupColumn("V40Gy (%)");
        ImGui::TableSetupColumn("V50Gy (%)");
        ImGui::TableSetupColumn("V60Gy (%)");
        ImGui::TableSetupColumn("CI");
        ImGui::TableSetupColumn("HI");
        // Plan-quality columns (geometric descriptors on estimated dose; not clinical).
        // Hidden by default so the table keeps its existing width for the established columns.
        // The header list and the per-row values both come from doseStatsQualityColumns(), so
        // they cannot drift apart; the mapping itself is pinned by a unit test.
        for (const auto& qc : qualityColumns)
            ImGui::TableSetupColumn(qc.header, ImGuiTableColumnFlags_DefaultHide);
        // Why a structure has no indices, when it has none. Hidden by default like the rest of the
        // family; see doseStatsNoteCell for the case it exists to cover.
        ImGui::TableSetupColumn(kNoteColumnHeader, ImGuiTableColumnFlags_DefaultHide);
        ImGui::TableHeadersRow();

        for (size_t i = 0; i < m_stats.size(); ++i) {
            const auto& s = m_stats[i];
            int colorIdx = static_cast<int>(i) % kNumColors;
            const StructureDoseStats* cs = hasComparison ? findCompare(s.name) : nullptr;

            ImGui::TableNextRow();
            int col = 0;

            // Structure name
            ImGui::TableSetColumnIndex(col++);
            ImGui::TextColored(ImVec4(kColors[colorIdx][0], kColors[colorIdx][1],
                                      kColors[colorIdx][2], 1.0f),
                              "%s", s.name.c_str());

            ImGui::TableSetColumnIndex(col++);
            ImGui::Text("%zu / %zu", s.numVoxels, s.totalStructureVoxels);
            ImGui::TableSetColumnIndex(col++);
            ImGui::Text("%.2f", s.coveragePercent());

            // Helper: render value, and if comparison exists, show diff on next line
            auto cell = [&](double val, double cmpVal, const char* valFmt, const char* diffFmt) {
                ImGui::TableSetColumnIndex(col++);
                ImGui::Text(valFmt, val);
                if (cs) {
                    renderDiff(val, cmpVal, diffFmt, s.name);
                }
            };

            cell(s.minDose,  cs ? cs->minDose  : 0, "%.2f", "%+.2f");
            cell(s.maxDose,  cs ? cs->maxDose  : 0, "%.2f", "%+.2f");
            cell(s.meanDose, cs ? cs->meanDose : 0, "%.2f", "%+.2f");
            cell(s.d2,       cs ? cs->d2       : 0, "%.2f", "%+.2f");
            cell(s.d5,       cs ? cs->d5       : 0, "%.2f", "%+.2f");
            cell(s.d95,      cs ? cs->d95      : 0, "%.2f", "%+.2f");
            cell(s.d98,      cs ? cs->d98      : 0, "%.2f", "%+.2f");
            cell(s.v20,      cs ? cs->v20      : 0, "%.1f", "%+.1f");
            cell(s.v40,      cs ? cs->v40      : 0, "%.1f", "%+.1f");
            cell(s.v50,      cs ? cs->v50      : 0, "%.1f", "%+.1f");
            cell(s.v60,      cs ? cs->v60      : 0, "%.1f", "%+.1f");

            // CI
            ImGui::TableSetColumnIndex(col++);
            if (s.conformityIndex > 0.0) {
                ImGui::Text("%.3f", s.conformityIndex);
                if (cs && cs->conformityIndex > 0.0)
                    renderDiff(s.conformityIndex, cs->conformityIndex, "%+.3f", s.name);
            } else {
                ImGui::TextDisabled("-");
            }

            // HI
            ImGui::TableSetColumnIndex(col++);
            if (s.homogeneityIndex > 0.0) {
                ImGui::Text("%.3f", s.homogeneityIndex);
                if (cs && cs->homogeneityIndex > 0.0)
                    renderDiff(s.homogeneityIndex, cs->homogeneityIndex, "%+.3f", s.name);
            } else {
                ImGui::TextDisabled("-");
            }

            // Plan-quality columns, rendered straight from the same list that declared the
            // headers, so a header can only ever carry its own field. "-" where a metric is
            // undefined for this structure (the target-only indices on an OAR, or a zero
            // denominator) — never a misleading 0.
            const auto rowColumns = doseStatsQualityColumns(s);
            const auto cmpColumns = cs ? doseStatsQualityColumns(*cs)
                                       : std::vector<DoseStatsQualityColumn>{};
            for (size_t q = 0; q < rowColumns.size(); ++q) {
                ImGui::TableSetColumnIndex(col++);
                const double v = rowColumns[q].value;
                if (v > 0.0) {
                    ImGui::Text(rowColumns[q].valueFmt, v);
                    // Provenance tag for the integral-dose column only, keyed to its header rather
                    // than its position. Emitted BEFORE the diff is suppressed, because the tag is
                    // most needed exactly when the comparison is invalid.
                    const bool isIntegralDose =
                        std::strcmp(rowColumns[q].header, kIntegralDoseColumnHeader) == 0;
                    if (cs && isIntegralDose && !s.bodySource.empty())
                        ImGui::TextDisabled("[%s]", s.bodySource.c_str());
                    // The generated BODY's integral dose is not comparable with an imported
                    // EXTERNAL's, so a diff across the two conventions would be meaningless.
                    if (cs && isIntegralDose && !s.bodySource.empty() && !cs->bodySource.empty() &&
                        s.bodySource != cs->bodySource) continue;
                    if (cs && cmpColumns[q].value > 0.0)
                        renderDiff(v, cmpColumns[q].value, "%+.3f", s.name);
                } else {
                    ImGui::TextDisabled("-");
                }
            }

            // The per-structure reason. Rendered as text, not a number, and deliberately NOT as a
            // "-": a dash is what an organ-at-risk shows, and the whole point of this column is to
            // distinguish "not a target" from "a target this dose grid cannot resolve".
            ImGui::TableSetColumnIndex(col++);
            const std::string note = doseStatsNoteCell(s);
            if (note.empty()) {
                ImGui::TextDisabled("-");
            } else {
                ImGui::TextWrapped("%s", note.c_str());
            }
        }

        ImGui::EndTable();
    }
    layout::popDenseTable();
}

} // namespace optirad
