#include "DVHPanel.hpp"
#include "../Theme.hpp"
#include "../Layout.hpp"
#include <imgui.h>
#include <algorithm>
#include <cmath>

namespace optirad {

DVHPanel::DVHPanel(GuiAppState& state) : m_state(state) {}

void DVHPanel::recompute() {
    m_stats.clear();
    m_dvhCurves.clear();
    m_compareStats.clear();
    m_compareDvhCurves.clear();

    auto& dm = m_state.doseStore;
    int selIdx = dm.getSelectedIdx();
    auto* sel = dm.getSelected();
    if (!sel || !sel->dose || !sel->grid || !m_state.patientData) return;

    // Primary dose (cached in GuiAppState)
    double rxDose = (m_state.plan && m_state.plan->getPrescribedDose() > 0)
                    ? m_state.plan->getPrescribedDose()
                    : PlanQualityIndices::kDefaultPrescriptionGy;
    m_stats = m_state.getOrComputeStats(selIdx, *m_state.patientData, rxDose);
    double maxDose = sel->dose->getMax();
    m_dvhMaxDose = static_cast<float>(maxDose);
    m_dvhCurves = PlanAnalysis::computeDVHCurves(m_stats, m_dvhMaxDose);

    // Comparison dose (also cached)
    int cmpIdx = dm.getCompareIdx();
    auto* cmp = dm.getCompare();
    if (cmp && cmp->dose && cmp->grid) {
        m_compareStats = m_state.getOrComputeStats(cmpIdx, *m_state.patientData, rxDose);
        double cmpMax = cmp->dose->getMax();
        if (cmpMax > maxDose) {
            m_dvhMaxDose = static_cast<float>(cmpMax);
        }
        m_compareDvhCurves = PlanAnalysis::computeDVHCurves(m_compareStats, m_dvhMaxDose);
    }

    // Initialize visibility flags for the max number of structures
    size_t maxStructures = std::max(m_dvhCurves.size(), m_compareDvhCurves.size());
    if (m_curveVisible.size() < maxStructures) {
        m_curveVisible.resize(maxStructures, 1);
    }

    resetView();
}

void DVHPanel::resetView() {
    m_xMin = 0.0f;
    m_xMax = m_dvhMaxDose > 0.0f ? m_dvhMaxDose : 1.0f;
    m_yMin = 0.0f;
    m_yMax = 100.0f;
}

void DVHPanel::render() {
    if (!m_visible) return;

    ImGui::Begin("DVH", &m_visible, ImGuiWindowFlags_HorizontalScrollbar);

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
        recompute();
        m_doseVersion = currentVersion;
        m_structSet = ss;
    }

    // Kept out of the UI (too verbose for the panel): DVHs use the same CT
    // voxels inside every loaded dose grid, not necessarily the whole organ.
    // See Dose Statistics for coverage. Structures without common coverage
    // are omitted (see log).
    renderDVH();

    ImGui::End();
}

void DVHPanel::renderDVH() {
    if (m_dvhCurves.empty()) {
        ImGui::TextDisabled("No DVH data.");
        return;
    }

    const auto& kColors = DoseColors::kColors;
    constexpr int kNumColors = DoseColors::kNumColors;

    bool hasComparison = !m_compareDvhCurves.empty();

    // Structure visibility toggles: collapsible and scrollable so a large
    // structure set doesn't push the plot out of view.
    // The "###DvhStructures" suffix pins the header's ImGui ID: without it the
    // dynamic count in the label text would change the ID on every toggle and
    // the section would silently collapse itself, losing the user's open state.
    char structLabel[64];
    int visibleCount = 0;
    for (size_t i = 0; i < m_curveVisible.size(); ++i)
        if (m_curveVisible[i]) ++visibleCount;
    snprintf(structLabel, sizeof(structLabel), "Structures (%d/%d visible)###DvhStructures",
             visibleCount, static_cast<int>(m_dvhCurves.size()));
    if (layout::accentHeader(structLabel)) {
        if (ImGui::SmallButton("All")) {
            for (auto& v : m_curveVisible) v = 1;
        }
        ImGui::SameLine();
        if (ImGui::SmallButton("None")) {
            for (auto& v : m_curveVisible) v = 0;
        }
        ImGui::BeginChild("DVHStructList", ImVec2(0.0f, 110.0f), true);
        for (size_t i = 0; i < m_dvhCurves.size(); ++i) {
            int colorIdx = static_cast<int>(i) % kNumColors;
            layout::sameLineIfFits(ImGui::GetFrameHeight() + ImGui::GetStyle().ItemInnerSpacing.x +
                                  ImGui::CalcTextSize(m_dvhCurves[i].structureName.c_str(), nullptr, true).x);
            ImGui::PushStyleColor(ImGuiCol_CheckMark,
                ImVec4(kColors[colorIdx][0], kColors[colorIdx][1], kColors[colorIdx][2], 1.0f));
            if (i < m_curveVisible.size()) {
                bool visible = (m_curveVisible[i] != 0);
                ImGui::Checkbox(m_dvhCurves[i].structureName.c_str(), &visible);
                m_curveVisible[i] = visible ? 1 : 0;
            }
            ImGui::PopStyleColor();
        }
        ImGui::EndChild();
    }

    if (hasComparison) {
        auto* cmpEntry = m_state.doseStore.getCompare();
        auto* selEntry = m_state.doseStore.getSelected();
        if (selEntry && cmpEntry) {
            ImGui::TextColored(ImVec4(0.6f, 0.8f, 1.0f, 1.0f),
                "Solid = %s | Dashed = %s", selEntry->name.c_str(), cmpEntry->name.c_str());
        }
    }

    // ── Interactive canvas ───────────────────────────────────────────────
    // Mouse wheel zooms (around the cursor), left-drag pans, double-click
    // resets, hovering a curve highlights it and shows its dose/volume.
    ImVec2 canvasPos = ImGui::GetCursorScreenPos();
    ImVec2 canvasSize = ImGui::GetContentRegionAvail();
    canvasSize.y = std::max(canvasSize.y, 200.0f);
    canvasSize.x = std::max(canvasSize.x, 300.0f);

    // Margins for axis labels
    const float marginLeft = 50.0f;
    const float marginBottom = 30.0f;
    const float marginTop = 10.0f;
    const float marginRight = 10.0f;

    ImVec2 plotOrigin(canvasPos.x + marginLeft, canvasPos.y + marginTop);
    ImVec2 plotSize(canvasSize.x - marginLeft - marginRight,
                     canvasSize.y - marginTop - marginBottom);

    ImDrawList* drawList = ImGui::GetWindowDrawList();

    const auto& tc = getThemeColors();

    // Background
    auto vecToCol32 = [](const ImVec4& v) {
        return IM_COL32(
            static_cast<int>(v.x * 255),
            static_cast<int>(v.y * 255),
            static_cast<int>(v.z * 255),
            static_cast<int>(v.w * 255));
    };

    // Data <-> pixel transforms for the current view window.
    const float xRange = m_xMax - m_xMin;
    const float yRange = m_yMax - m_yMin;
    auto doseToX = [&](float d) { return plotOrigin.x + (d - m_xMin) / xRange * plotSize.x; };
    auto volToY = [&](float v) { return plotOrigin.y + plotSize.y - (v - m_yMin) / yRange * plotSize.y; };
    auto xToDose = [&](float x) { return m_xMin + (x - plotOrigin.x) / plotSize.x * xRange; };
    auto yToVol = [&](float y) { return m_yMin + (plotOrigin.y + plotSize.y - y) / plotSize.y * yRange; };

    // Input surface over the plot area.
    ImGui::SetCursorScreenPos(ImVec2(canvasPos.x, plotOrigin.y));
    ImGui::InvisibleButton("##dvhplot", plotSize);
    const bool plotHover = ImGui::IsItemHovered();
    const ImVec2 mouse = ImGui::GetMousePos();

    if (plotHover) {
        // Zoom around the cursor position.
        float wheel = ImGui::GetIO().MouseWheel;
        if (wheel != 0.0f) {
            const float factor = std::pow(1.18f, -wheel);
            const float cx = xToDose(mouse.x);
            const float cy = yToVol(mouse.y);
            float nxHalf = xRange * 0.5f * factor;
            float nyHalf = yRange * 0.5f * factor;
            // Keep a sane minimum span (0.5 Gy x 0.5%).
            if (nxHalf * 2.0f >= 0.5f && nyHalf * 2.0f >= 0.5f) {
                const float rx = (cx - m_xMin) / xRange;
                const float ry = (m_yMax - cy) / yRange;
                m_xMin = cx - rx * (nxHalf * 2.0f);
                m_xMax = m_xMin + nxHalf * 2.0f;
                m_yMax = cy + ry * (nyHalf * 2.0f);
                m_yMin = m_yMax - nyHalf * 2.0f;
            }
        }
        // Drag to pan.
        if (ImGui::IsItemActive() && ImGui::IsMouseDown(ImGuiMouseButton_Left)) {
            const ImVec2 dd = ImGui::GetMouseDragDelta(ImGuiMouseButton_Left);
            if (dd.x != 0.0f || dd.y != 0.0f) {
                const float dx = -dd.x / plotSize.x * xRange;
                const float dy = dd.y / plotSize.y * yRange;
                m_xMin += dx; m_xMax += dx;
                m_yMin += dy; m_yMax += dy;
                ImGui::ResetMouseDragDelta(ImGuiMouseButton_Left);
                m_panning = true;
            }
        }
        if (ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)) resetView();
    }
    if (!ImGui::IsMouseDown(ImGuiMouseButton_Left)) m_panning = false;

    drawList->AddRectFilled(
        ImVec2(plotOrigin.x, plotOrigin.y),
        ImVec2(plotOrigin.x + plotSize.x, plotOrigin.y + plotSize.y),
        vecToCol32(tc.dvhBackground));

    // Grid with "nice" steps for the current view window.
    auto niceStep = [](float range, int targetTicks) {
        const float raw = range / std::max(targetTicks, 1);
        const float mag = std::pow(10.0f, std::floor(std::log10(std::max(raw, 1e-6f))));
        const float norm = raw / mag;
        float step = 10.0f;
        if (norm < 1.5f) step = 1.0f;
        else if (norm < 3.0f) step = 2.0f;
        else if (norm < 7.0f) step = 5.0f;
        return step * mag;
    };
    char buf[32];
    const float xStep = niceStep(xRange, 8);
    const float yStep = niceStep(yRange, 6);
    const int xDecimals = xStep >= 10.0f ? 0 : (xStep >= 1.0f ? 1 : 2);
    const int yDecimals = yStep >= 10.0f ? 0 : (yStep >= 1.0f ? 1 : 2);
    for (float d = std::ceil(m_xMin / xStep) * xStep; d <= m_xMax + 1e-4f; d += xStep) {
        float x = doseToX(d);
        drawList->AddLine(ImVec2(x, plotOrigin.y), ImVec2(x, plotOrigin.y + plotSize.y),
                          vecToCol32(tc.dvhGrid));
        snprintf(buf, sizeof(buf), "%.*f", xDecimals, d);
        ImVec2 ts = ImGui::CalcTextSize(buf);
        drawList->AddText(ImVec2(x - ts.x * 0.5f, plotOrigin.y + plotSize.y + 5),
                          vecToCol32(tc.dvhLabel), buf);
    }
    for (float v = std::ceil(m_yMin / yStep) * yStep; v <= m_yMax + 1e-4f; v += yStep) {
        float y = volToY(v);
        drawList->AddLine(ImVec2(plotOrigin.x, y), ImVec2(plotOrigin.x + plotSize.x, y),
                          vecToCol32(tc.dvhGrid));
        snprintf(buf, sizeof(buf), "%.*f%%", yDecimals, v);
        ImVec2 ts = ImGui::CalcTextSize(buf);
        drawList->AddText(ImVec2(plotOrigin.x - 6.0f - ts.x, y - ts.y * 0.5f),
                          vecToCol32(tc.dvhLabel), buf);
    }

    // Axis titles
    snprintf(buf, sizeof(buf), "Dose (Gy)");
    {
        ImVec2 ts = ImGui::CalcTextSize(buf);
        drawList->AddText(ImVec2(plotOrigin.x + plotSize.x * 0.5f - ts.x * 0.5f,
                                 plotOrigin.y + plotSize.y + 16),
                          vecToCol32(tc.dvhLabel), buf);
    }

    // Prescription line (dashed) when a plan prescription exists.
    const double rxPlan = m_state.plan ? m_state.plan->getPrescribedDose() : 0.0;
    if (rxPlan > 0.0 && rxPlan >= m_xMin && rxPlan <= m_xMax) {
        const float rx = doseToX(static_cast<float>(rxPlan));
        for (float yy = plotOrigin.y; yy < plotOrigin.y + plotSize.y; yy += 6.0f) {
            drawList->AddLine(ImVec2(rx, yy), ImVec2(rx, std::min(yy + 3.0f, plotOrigin.y + plotSize.y)),
                              vecToCol32(tc.headerText), 1.0f);
        }
        snprintf(buf, sizeof(buf), "Rx %.1f", rxPlan);
        ImVec2 ts = ImGui::CalcTextSize(buf);
        drawList->AddText(ImVec2(rx + 3.0f, plotOrigin.y + 2.0f), vecToCol32(tc.headerText), buf);
    }

    // Border
    drawList->AddRect(
        ImVec2(plotOrigin.x, plotOrigin.y),
        ImVec2(plotOrigin.x + plotSize.x, plotOrigin.y + plotSize.y),
        vecToCol32(tc.dvhBorder));

    // Find the visible curve closest to the cursor (within 6 px) for hover,
    // in either the primary or the comparison set. The hovered structure's
    // name also highlights its counterpart in the other dose.
    m_hoveredIdx = -1;
    m_hoveredCmpIdx = -1;
    m_hoveredName.clear();
    if (plotHover && !m_panning) {
        float best = 6.0f;
        auto scan = [&](const std::vector<DVHCurveData>& curves, bool primary) {
            for (size_t ci = 0; ci < curves.size(); ++ci) {
                if (ci < m_curveVisible.size() && m_curveVisible[ci] == 0) continue;
                const auto& curve = curves[ci];
                for (size_t j = 1; j < curve.doses.size(); ++j) {
                    float x0 = doseToX(curve.doses[j-1]), y0 = volToY(curve.volumes[j-1]);
                    float x1 = doseToX(curve.doses[j]), y1 = volToY(curve.volumes[j]);
                    if ((x0 < plotOrigin.x - 8 && x1 < plotOrigin.x - 8) ||
                        (x0 > plotOrigin.x + plotSize.x + 8 && x1 > plotOrigin.x + plotSize.x + 8))
                        continue;
                    // Point-segment distance (clamped to the segment).
                    float dx = x1 - x0, dy = y1 - y0;
                    float len2 = dx * dx + dy * dy;
                    float t = len2 > 1e-6f ? ((mouse.x - x0) * dx + (mouse.y - y0) * dy) / len2 : 0.0f;
                    t = std::clamp(t, 0.0f, 1.0f);
                    float px = x0 + t * dx, py = y0 + t * dy;
                    float dist = std::hypot(mouse.x - px, mouse.y - py);
                    if (dist < best) {
                        best = dist;
                        if (primary) m_hoveredIdx = static_cast<int>(ci);
                        else m_hoveredCmpIdx = static_cast<int>(ci);
                        m_hoveredName = curve.structureName;
                    }
                }
            }
        };
        scan(m_dvhCurves, true);
        scan(m_compareDvhCurves, false);
    }
    const bool anyHover = m_hoveredIdx >= 0 || m_hoveredCmpIdx >= 0;

    // Helper lambda to draw solid DVH curves
    auto drawCurvesSolid = [&](const std::vector<DVHCurveData>& curves, float thickness) {
        for (size_t ci = 0; ci < curves.size(); ++ci) {
            if (ci >= m_curveVisible.size() || m_curveVisible[ci] == 0) continue;

            const auto& curve = curves[ci];
            int colorIdx = static_cast<int>(ci) % kNumColors;
            const bool hovered = !m_hoveredName.empty() && curve.structureName == m_hoveredName;
            // Dim the other curves while one is hovered.
            const float alpha = (anyHover && !hovered) ? 0.25f : 1.0f;
            ImU32 lineColor = IM_COL32(
                static_cast<int>(kColors[colorIdx][0] * 255),
                static_cast<int>(kColors[colorIdx][1] * 255),
                static_cast<int>(kColors[colorIdx][2] * 255),
                static_cast<int>(alpha * 255));
            const float w = hovered ? thickness + 1.5f : thickness;

            for (size_t j = 1; j < curve.doses.size(); ++j) {
                float x0 = doseToX(curve.doses[j-1]);
                float y0 = volToY(curve.volumes[j-1]);
                float x1 = doseToX(curve.doses[j]);
                float y1 = volToY(curve.volumes[j]);

                if (x0 <= plotOrigin.x + plotSize.x && x1 >= plotOrigin.x) {
                    drawList->AddLine(ImVec2(x0, y0), ImVec2(x1, y1), lineColor, w);
                }
            }
        }
    };

    // Helper lambda to draw dashed DVH curves (dash=8px, gap=6px)
    auto drawCurvesDashed = [&](const std::vector<DVHCurveData>& curves, float thickness) {
        constexpr float dashLen = 8.0f;
        constexpr float gapLen  = 6.0f;
        constexpr float patternLen = dashLen + gapLen;

        for (size_t ci = 0; ci < curves.size(); ++ci) {
            if (ci >= m_curveVisible.size() || m_curveVisible[ci] == 0) continue;

            const auto& curve = curves[ci];
            int colorIdx = static_cast<int>(ci) % kNumColors;
            const bool hovered = !m_hoveredName.empty() && curve.structureName == m_hoveredName;
            const float alpha = (anyHover && !hovered) ? 0.25f : 1.0f;
            ImU32 lineColor = IM_COL32(
                static_cast<int>(kColors[colorIdx][0] * 255),
                static_cast<int>(kColors[colorIdx][1] * 255),
                static_cast<int>(kColors[colorIdx][2] * 255),
                static_cast<int>(alpha * 255));
            const float hoverThickness = hovered ? thickness + 1.5f : thickness;

            float accumLen = 0.0f; // running length along the polyline for dash pattern

            for (size_t j = 1; j < curve.doses.size(); ++j) {
                float x0 = doseToX(curve.doses[j-1]);
                float y0 = volToY(curve.volumes[j-1]);
                float x1 = doseToX(curve.doses[j]);
                float y1 = volToY(curve.volumes[j]);

                float dx = x1 - x0, dy = y1 - y0;
                float segLen = std::sqrt(dx * dx + dy * dy);
                if (segLen < 0.5f) { accumLen += segLen; continue; }
                float ux = dx / segLen, uy = dy / segLen;

                float t = 0.0f;
                while (t < segLen) {
                    float posInPattern = std::fmod(accumLen + t, patternLen);
                    bool inDash = (posInPattern < dashLen);
                    float remaining = inDash ? (dashLen - posInPattern) : (patternLen - posInPattern);
                    float tEnd = std::min(t + remaining, segLen);

                    if (inDash) {
                        float sx = x0 + ux * t,  sy = y0 + uy * t;
                        float ex = x0 + ux * tEnd, ey = y0 + uy * tEnd;
                        if (sx <= plotOrigin.x + plotSize.x && ex >= plotOrigin.x) {
                            drawList->AddLine(ImVec2(sx, sy), ImVec2(ex, ey), lineColor, hoverThickness);
                        }
                    }
                    t = tEnd;
                }
                accumLen += segLen;
            }
        }
    };

    // Draw comparison curves first (dashed, behind)
    if (hasComparison) {
        drawCurvesDashed(m_compareDvhCurves, 1.5f);
    }

    // Draw primary curves (solid, thicker)
    drawCurvesSolid(m_dvhCurves, 2.0f);

    // Hover readout: markers + values at the cursor's dose for the hovered
    // structure, including its counterpart in the comparison dose.
    auto volumeAt = [](const DVHCurveData& curve, float dose) {
        float vol = 0.0f;
        for (size_t j = 1; j < curve.doses.size(); ++j) {
            if (curve.doses[j] >= dose) {
                float t = (dose - curve.doses[j-1]) /
                          std::max(curve.doses[j] - curve.doses[j-1], 1e-6f);
                vol = curve.volumes[j-1] + t * (curve.volumes[j] - curve.volumes[j-1]);
                return vol;
            }
            vol = curve.volumes[j-1];
        }
        return vol;
    };
    auto marker = [&](int idx, const DVHCurveData& curve, float dose, float vol) {
        int colorIdx = idx % kNumColors;
        ImU32 col = IM_COL32(
            static_cast<int>(kColors[colorIdx][0] * 255),
            static_cast<int>(kColors[colorIdx][1] * 255),
            static_cast<int>(kColors[colorIdx][2] * 255), 255);
        const float mx = doseToX(dose), my = volToY(vol);
        if (my >= plotOrigin.y - 4 && my <= plotOrigin.y + plotSize.y + 4) {
            drawList->AddCircleFilled(ImVec2(mx, my), 3.5f, col);
            drawList->AddCircle(ImVec2(mx, my), 3.5f, IM_COL32(255, 255, 255, 200));
        }
    };

    const bool showTip = !m_hoveredName.empty();
    if (showTip) {
        const float dose = xToDose(mouse.x);
        char line1[128], line2[128], line3[128];
        bool havePrimary = m_hoveredIdx >= 0 && m_hoveredIdx < static_cast<int>(m_dvhCurves.size());
        bool haveCmp = m_hoveredCmpIdx >= 0 && m_hoveredCmpIdx < static_cast<int>(m_compareDvhCurves.size());
        float volP = 0.0f, volC = 0.0f;
        if (havePrimary) {
            const auto& curve = m_dvhCurves[m_hoveredIdx];
            volP = volumeAt(curve, dose);
            marker(m_hoveredIdx, curve, dose, volP);
            snprintf(line1, sizeof(line1), "%s: %.1f Gy  %.1f%%",
                     curve.structureName.c_str(), dose, volP);
        } else {
            line1[0] = '\0';
        }
        if (haveCmp) {
            const auto& curve = m_compareDvhCurves[m_hoveredCmpIdx];
            volC = volumeAt(curve, dose);
            marker(m_hoveredCmpIdx, curve, dose, volC);
            // Always the structure name: the dashed style already identifies
            // the comparison dose (see the "Solid = ... | Dashed = ..." hint).
            snprintf(line2, sizeof(line2), "%s (dashed): %.1f%%",
                     curve.structureName.c_str(), volC);
        } else {
            line2[0] = '\0';
        }
        if (havePrimary && haveCmp) {
            snprintf(line3, sizeof(line3), "diff: %+.1f%%", volP - volC);
        } else {
            line3[0] = '\0';
        }

        // Reserve the remaining space under the plot (axis labels); the
        // InvisibleButton already reserved the plot area itself.
        ImGui::Dummy(ImVec2(0.0f, marginBottom));

        // Manual tooltip near the cursor (the plot item is not the last one).
        auto* fdl = ImGui::GetForegroundDrawList();
        const char* lines[3] = {line1, line2, line3};
        float w = 0.0f;
        int n = 0;
        for (const char* l : lines) {
            if (!l[0]) continue;
            w = std::max(w, ImGui::CalcTextSize(l).x);
            ++n;
        }
        const float lh = ImGui::GetTextLineHeight();
        ImVec2 tpos(mouse.x + 14.0f, mouse.y + 14.0f);
        ImVec2 tmin(tpos.x - 4.0f, tpos.y - 2.0f);
        ImVec2 tmax(tpos.x + w + 4.0f, tpos.y + n * lh + 2.0f);
        fdl->AddRectFilled(tmin, tmax, IM_COL32(0, 0, 0, 200), 3.0f);
        fdl->AddRect(tmin, tmax, IM_COL32(255, 255, 255, 60), 3.0f);
        int row = 0;
        for (const char* l : lines) {
            if (!l[0]) continue;
            fdl->AddText(ImVec2(tpos.x, tpos.y + row * lh), IM_COL32(255, 255, 255, 255), l);
            ++row;
        }
    } else {
        ImGui::Dummy(ImVec2(0.0f, marginBottom));
    }
}

} // namespace optirad
