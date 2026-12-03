#include "PlanningPanel.hpp"
#include "../Layout.hpp"
#include "Theme.hpp"
#include "core/workflow/PlanBuilder.hpp"
#include "core/workflow/ImportedPlanConverter.hpp"
#include "core/workflow/DoseCalculationPipeline.hpp"
#include "dose/FluenceDoseOperator.hpp"
#include "utils/Logger.hpp"
#include <imgui.h>
#include <imgui_internal.h>
#include <cmath>
#include <sstream>

namespace optirad {

static const char* kRadiationModes[] = { "photons" };
static const char* kMachines[] = { "Generic", "TrueBeamSTx_6X", "TrueBeamSTx_6FFF", "Varian_TrueBeam6MV" };
static const bool kIsPhaseSpace[] = { false, false, false, true };

// Helper callback for ImGui InputText with std::string
static int InputTextCallback(ImGuiInputTextCallbackData* data) {
    if (data->EventFlag == ImGuiInputTextFlags_CallbackResize) {
        std::string* str = static_cast<std::string*>(data->UserData);
        str->resize(data->BufTextLen);
        data->Buf = &(*str)[0];
    }
    return 0;
}

// Helper wrapper for InputTextMultiline with std::string
static bool InputTextMultilineString(const char* label, std::string* str, const ImVec2& size = ImVec2(0, 0), ImGuiInputTextFlags flags = 0) {
    flags |= ImGuiInputTextFlags_CallbackResize;
    str->reserve(256);  // Initial capacity
    return ImGui::InputTextMultiline(label, &(*str)[0], str->capacity() + 1, size, flags, InputTextCallback, str);
}

PlanningPanel::PlanningPanel(GuiAppState& state) : m_state(state) {
    const auto defaultMachine = PlanConfig{}.machineName;
    for (int i = 0; i < IM_ARRAYSIZE(kMachines); ++i) {
        if (defaultMachine == kMachines[i]) {
            m_machineIdx = i;
            break;
        }
    }
}

void PlanningPanel::renderImportedPlan() {
    const ImportedPlan* imported = m_state.patientData->getImportedPlan();
    if (!imported || imported->beams.empty()) return;
    if (!layout::accentHeader("Imported RTPLAN", ImGuiTreeNodeFlags_DefaultOpen)) return;
    ImGui::Indent();

    double totalMu = 0.0;
    size_t arcs = 0;
    for (const auto& beam : imported->beams) {
        totalMu += beam.metersetMU;
        arcs += beam.isArc ? 1 : 0;
    }
    ImGui::Text("'%s': %d fraction(s)", imported->label.c_str(), imported->numFractions);
    if (imported->prescribedDose > 0.0) {
        ImGui::SameLine();
        ImGui::Text("| %.2f Gy", imported->prescribedDose);
    }
    ImGui::Text("%zu beam(s), %zu arc(s), %.1f MU/fraction", imported->beams.size(), arcs, totalMu);
    if (m_state.importedPlan && m_state.plan != m_state.importedPlan)
        ImGui::TextDisabled("Select the imported dose to show the RTPLAN and its delivery.");

    const bool busy = m_state.taskRunning;
    if (busy) ImGui::BeginDisabled();
    if (ImGui::Button("Apply RTPLAN settings", layout::fullWidthButtonSize("Apply RTPLAN settings", 30)))
        applyImportedPlan();
    if (busy) ImGui::EndDisabled();
    if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
        ImGui::SetTooltip("Copies the RTPLAN's beams/arcs, fractions and the RTDOSE grid resolution into the\n"
                          "planning parameters below; then Create Plan. Its isocenter and prescription are\n"
                          "used by Create Plan while an RTPLAN is imported.");

    m_importedDose.render(m_state.daoDose);
    ImGui::Unindent();
    ImGui::Spacing();
}

void PlanningPanel::applyImportedPlan() {
    const ImportedPlan* imported = m_state.patientData->getImportedPlan();
    if (!imported) return;
    PlanConfig cfg;
    ImportedPlanConverter::applyToPlanConfig(*imported, cfg);

    auto joined = [](const std::vector<double>& values) {
        std::ostringstream ss;
        for (size_t i = 0; i < values.size(); ++i) ss << (i ? " " : "") << values[i];
        return ss.str();
    };
    if (cfg.deliveryMode == DeliveryMode::VMAT) {
        m_deliveryIdx = 1;
        m_arcs.clear();
        for (const auto& arc : cfg.vmat.arcs) {
            ArcUi ui;
            ui.start = static_cast<float>(arc.startAngle);
            ui.stop = static_cast<float>(arc.stopAngle);
            ui.clockwise = arc.clockwise;
            ui.couch = static_cast<float>(arc.couchAngle);
            ui.collimator = static_cast<float>(arc.collimatorAngle);
            m_arcs.push_back(ui);
        }
        m_cpSpacing = static_cast<float>(cfg.vmat.controlPointSpacingDeg);
    } else {
        m_deliveryIdx = 0;
        m_gantryMode = 1;
        m_gantryListBuf = joined(cfg.gantryAngles);
        m_couchMode = 1;
        m_couchListBuf = joined(cfg.couchAngles);
        m_collimatorListBuf = joined(cfg.collimatorAngles);
    }
    m_numFractions = cfg.numFractions;
    if (const auto& grid = m_state.patientData->getImportedDoseGridResolution())
        for (int i = 0; i < 3; ++i) m_doseResolution[i] = static_cast<float>((*grid)[i]);
    // The RTPLAN's beam mode picks the machine when one matches; a phase-space machine is never kept, since the
    // imported leaves are recomputed with the pencil-beam engine.
    const std::string machine = !ImportedPlanConverter::suggestMachine(*imported).empty() || kIsPhaseSpace[m_machineIdx]
        ? cfg.machineName : std::string(kMachines[m_machineIdx]);
    for (int i = 0; i < IM_ARRAYSIZE(kMachines); ++i)
        if (machine == kMachines[i]) m_machineIdx = i;
    Logger::info("Planning parameters set from RTPLAN '" + imported->label + "'");
}

PlanningPanel::~PlanningPanel() {
    if (m_stfThread.joinable()) m_stfThread.join();
    if (m_dijThread.joinable()) m_dijThread.join();
}

void PlanningPanel::update() {
    if (m_isGeneratingStf && m_stfGenerationDone.exchange(false)) {
        if (m_stfThread.joinable()) m_stfThread.join();
        m_isGeneratingStf = false;
        m_state.taskRunning = false;
        m_state.workingPlan = m_state.plan;
    }

    if (m_isCalculatingDij && m_dijCalcDone.exchange(false)) {
        if (m_dijThread.joinable()) m_dijThread.join();
        m_isCalculatingDij = false;
        m_state.cancelFlag = false;
        m_state.taskRunning = false;
        Logger::info("Dij calculation complete");
    }
}

void PlanningPanel::render() {
    if (!m_visible) return;

    ImGui::Begin("Planning", &m_visible, ImGuiWindowFlags_HorizontalScrollbar);

    // Gate: need DICOM data first
    if (!m_state.dicomLoaded()) {
        ImGui::TextDisabled("Load DICOM data first to configure a plan.");
        ImGui::End();
        return;
    }

    renderImportedPlan();

    // ── Radiation Mode ──
    if (layout::accentHeader("Radiation Mode", ImGuiTreeNodeFlags_DefaultOpen)) {
        ImGui::Indent();
        layout::combo("Mode", &m_radiationModeIdx, kRadiationModes, IM_ARRAYSIZE(kRadiationModes));
        layout::combo("Machine", &m_machineIdx, kMachines, IM_ARRAYSIZE(kMachines));
        const auto& col = getThemeColors();
        if (kIsPhaseSpace[m_machineIdx]) {
            ImGui::TextColored(col.phaseSpace, "Phase-space (IAEA PSF)");
        } else {
            ImGui::TextColored(col.generic, "Generic (pencil-beam)");
        }
        ImGui::Unindent();
    }

    // ── Delivery technique ──
    if (layout::accentHeader("Delivery", ImGuiTreeNodeFlags_DefaultOpen)) {
        ImGui::Indent();
        static const char* kDelivery[] = { "SMLC (step-and-shoot IMRT)", "VMAT (arcs)" };
        layout::combo("Technique", &m_deliveryIdx, kDelivery, IM_ARRAYSIZE(kDelivery));
        if (m_deliveryIdx == 1) {
            ImGui::TextDisabled("VMAT is optimized with direct aperture optimization (DAO): apertures and MU\n"
                                "are optimized against the objectives at increasing control point resolution.");
            // Arcs styled like the dose list: dense bordered table, compact
            // columns, and right-click on a row to delete it.
            const float fieldW = 80.0f;
            // Zero horizontal cell padding so the inputs touch the cell
            // borders (the default 8px gap reads as black space between cells).
            ImGui::PushStyleVar(ImGuiStyleVar_CellPadding, ImVec2(0.0f, 2.0f));
            if (ImGui::BeginTable("Arcs", 5,
                                  ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg |
                                      ImGuiTableFlags_NoSavedSettings,
                                  layout::tableSize(m_arcs.size(), ImGui::GetFrameHeight()))) {
                ImGui::TableSetupColumn("Start", ImGuiTableColumnFlags_WidthFixed, fieldW);
                ImGui::TableSetupColumn("Stop", ImGuiTableColumnFlags_WidthFixed, fieldW);
                ImGui::TableSetupColumn("Dir", ImGuiTableColumnFlags_WidthFixed,
                                        layout::comboWidth("CCW") + 8.0f);
                ImGui::TableSetupColumn("Couch", ImGuiTableColumnFlags_WidthFixed, fieldW);
                ImGui::TableSetupColumn("Collimator", ImGuiTableColumnFlags_WidthFixed,
                                        std::max(fieldW, ImGui::CalcTextSize("Collimator").x + 8.0f));
                ImGui::TableHeadersRow();

                int toRemove = -1;
                for (size_t a = 0; a < m_arcs.size(); ++a) {
                    auto& arc = m_arcs[a];
                    ImGui::PushID(static_cast<int>(a));
                    ImGui::TableNextRow();

                    ImGui::TableNextColumn();
                    ImGui::SetNextItemWidth(-1);
                    ImGui::InputFloat("##start", &arc.start, 0.0f, 0.0f, "%.1f");
                    ImGui::TableNextColumn();
                    ImGui::SetNextItemWidth(-1);
                    ImGui::InputFloat("##stop", &arc.stop, 0.0f, 0.0f, "%.1f");
                    ImGui::TableNextColumn();
                    int dir = arc.clockwise ? 0 : 1;
                    static const char* kDir[] = { "CW", "CCW" };
                    ImGui::SetNextItemWidth(-1);
                    if (ImGui::Combo("##dir", &dir, kDir, IM_ARRAYSIZE(kDir))) arc.clockwise = (dir == 0);
                    ImGui::TableNextColumn();
                    ImGui::SetNextItemWidth(-1);
                    ImGui::InputFloat("##couch", &arc.couch, 0.0f, 0.0f, "%.1f");
                    ImGui::TableNextColumn();
                    ImGui::SetNextItemWidth(-1);
                    ImGui::InputFloat("##coll", &arc.collimator, 0.0f, 0.0f, "%.1f");
                    ImGui::PopID();
                }
                // Right-click on a row: Delete context menu. TableGetHoveredRow()
                // counts the header row, so arc index = hovered row - 1.
                const int hoveredRow = ImGui::TableGetHoveredRow() - 1;
                ImGui::EndTable();

                if (hoveredRow >= 0 &&
                    ImGui::IsMouseClicked(ImGuiMouseButton_Right)) {
                    m_arcCtxRow = hoveredRow;
                    ImGui::OpenPopup("ArcCtxMenu");
                }
                if (ImGui::BeginPopup("ArcCtxMenu")) {
                    if (m_arcCtxRow >= 0 && m_arcCtxRow < static_cast<int>(m_arcs.size())) {
                        ImGui::TextDisabled("Arc %d", m_arcCtxRow + 1);
                        if (ImGui::MenuItem("Delete")) toRemove = m_arcCtxRow;
                    }
                    ImGui::EndPopup();
                }
                if (toRemove >= 0) m_arcs.erase(m_arcs.begin() + toRemove);
            }
            ImGui::PopStyleVar();
            if (ImGui::SmallButton("+ Add arc")) {
                ArcUi next = m_arcs.back();
                std::swap(next.start, next.stop);   // second arc returns the other way
                next.clockwise = !next.clockwise;
                m_arcs.push_back(next);
            }

            ImGui::SetNextItemWidth(95.0f);
            ImGui::InputFloat("Control point spacing (deg)", &m_cpSpacing, 0.0f, 0.0f, "%.1f");
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Angular width of one delivered control point: the spacing of the\n"
                                  "last DAO resolution (one beam per control point).");
            if (m_cpSpacing > 0.0f) {
                VmatSettings preview;
                preview.arcs.clear();
                for (const auto& arc : m_arcs) {
                    ArcSpec spec;
                    spec.startAngle = arc.start; spec.stopAngle = arc.stop;
                    spec.clockwise = arc.clockwise; spec.couchAngle = arc.couch;
                    spec.collimatorAngle = arc.collimator;
                    preview.arcs.push_back(spec);
                }
                preview.controlPointSpacingDeg = m_cpSpacing;
                ImGui::Text("%zu control points", ArcGeometry::controlPoints(preview).size());
            }
        }
        ImGui::Unindent();
    }
    const bool isVmat = (m_deliveryIdx == 1);

    // ── Fractions ──
    if (layout::accentHeader("Fractions", ImGuiTreeNodeFlags_DefaultOpen)) {
        ImGui::Indent();
        ImGui::SetNextItemWidth(120.0f);
        ImGui::InputInt("Num Fractions", &m_numFractions);
        if (m_numFractions < 1) m_numFractions = 1;
        ImGui::Unindent();
    }

    if (!isVmat) {
    // ── Gantry Angles ──
    if (layout::accentHeader("Gantry Angles", ImGuiTreeNodeFlags_DefaultOpen)) {
        ImGui::Indent();
        ImGui::RadioButton("Range##gantry", &m_gantryMode, 0); ImGui::SameLine();
        ImGui::RadioButton("List##gantry", &m_gantryMode, 1);

        if (m_gantryMode == 0) {
            ImGui::InputFloat("Start (deg)##gantry", &m_gantryStart, 0.0f, 0.0f, "%.1f");
            ImGui::InputFloat("Step (deg)##gantry", &m_gantryStep, 0.0f, 0.0f, "%.1f");
            ImGui::InputFloat("Stop (deg)##gantry", &m_gantryStop, 0.0f, 0.0f, "%.1f");
            int numGantry = 0;
            if (m_gantryStep > 0.0f && m_gantryStop > m_gantryStart) {
                numGantry = static_cast<int>(std::ceil((m_gantryStop - m_gantryStart) / m_gantryStep));
            }
            ImGui::Text("Gantry entries: %d", numGantry);
        } else {
            InputTextMultilineString("##gantryList", &m_gantryListBuf, ImVec2(-1, ImGui::GetTextLineHeight() * 4));
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Space-separated gantry angles in degrees.\nExample: 0 90 180 270");
            // Count entries
            int cnt = 0;
            { std::istringstream ss(m_gantryListBuf); double v; while (ss >> v) ++cnt; }
            ImGui::Text("Gantry entries: %d", cnt);
        }
        ImGui::Unindent();
    }

    // ── Couch Angles ──
    if (layout::accentHeader("Couch Angles", ImGuiTreeNodeFlags_DefaultOpen)) {
        ImGui::Indent();
        ImGui::RadioButton("Range##couch", &m_couchMode, 0); ImGui::SameLine();
        ImGui::RadioButton("List##couch", &m_couchMode, 1);

        if (m_couchMode == 0) {
            ImGui::InputFloat("Start (deg)##couch", &m_couchStart, 0.0f, 0.0f, "%.1f");
            ImGui::InputFloat("Step (deg)##couch", &m_couchStep, 0.0f, 0.0f, "%.1f");
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Set to 0 for a single couch angle (= Start) on every beam.\n"
                                  "Step > 0 creates a multi-arc plan: each couch angle\n"
                                  "sweeps through ALL gantry angles (Cartesian product).\n"
                                  "Total beams = gantry_entries x couch_entries.");
            ImGui::InputFloat("Stop (deg)##couch", &m_couchStop, 0.0f, 0.0f, "%.1f");

            if (m_couchStep <= 0.0f) {
                ImGui::Text("Single couch angle: %.1f deg (all beams)", m_couchStart);
            } else {
                int numCouch = 0;
                if (m_couchStop > m_couchStart) {
                    numCouch = static_cast<int>(std::ceil((m_couchStop - m_couchStart) / m_couchStep));
                }
                ImGui::Text("Couch entries: %d", numCouch);
            }
        } else {
            InputTextMultilineString("##couchList", &m_couchListBuf, ImVec2(-1, ImGui::GetTextLineHeight() * 4));
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Space-separated couch angles in degrees (paired 1:1 with gantry).\nExample: 0 10 20 30");
            int cnt = 0;
            { std::istringstream ss(m_couchListBuf); double v; while (ss >> v) ++cnt; }
            ImGui::Text("Couch entries: %d", cnt);
        }
        ImGui::Unindent();
    }

    // ── Collimator Angles ──
    if (layout::accentHeader("Collimator Angles")) {
        ImGui::Indent();
        InputTextMultilineString("##collimatorList", &m_collimatorListBuf, ImVec2(-1, ImGui::GetTextLineHeight() * 3));
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("Space-separated collimator angles in degrees (paired 1:1 with gantry).\n"
                              "Empty: 0 on every beam.");
        ImGui::Unindent();
    }

    // ── Beam count ──
    {
        int numGantry = 0;
        if (m_gantryMode == 0) {
            if (m_gantryStep > 0.0f && m_gantryStop > m_gantryStart)
                numGantry = static_cast<int>(std::ceil((m_gantryStop - m_gantryStart) / m_gantryStep));
        } else {
            std::istringstream ss(m_gantryListBuf); double v; while (ss >> v) ++numGantry;
        }

        int numBeams = numGantry;
        if (m_couchMode == 0 && m_couchStep > 0.0f && m_couchStop > m_couchStart) {
            int numCouch = static_cast<int>(std::ceil((m_couchStop - m_couchStart) / m_couchStep));
            if (numCouch > 1) {
                numBeams = numGantry * numCouch;
                ImGui::Text("Number of beams: %d  (%d gantry x %d arcs)",
                            numBeams, numGantry, numCouch);
            } else {
                ImGui::Text("Number of beams: %d", numBeams);
            }
        } else if (m_couchMode == 1) {
            // Paired 1:1 — beam count = max of gantry/couch lists
            int numCouchList = 0;
            { std::istringstream ss(m_couchListBuf); double v; while (ss >> v) ++numCouchList; }
            numBeams = std::max(numGantry, numCouchList);
            ImGui::Text("Number of beams: %d  (paired 1:1)", numBeams);
        } else {
            ImGui::Text("Number of beams: %d", numBeams);
        }
    }

    } // !isVmat

    // ── Bixel Width (only for generic machines) ──
    if (!kIsPhaseSpace[m_machineIdx]) {
        if (layout::accentHeader("Bixel Width", ImGuiTreeNodeFlags_DefaultOpen)) {
            ImGui::Indent();
            ImGui::SetNextItemWidth(120.0f);
            ImGui::InputFloat("Width (mm)", &m_bixelWidth, 0.0f, 0.0f, "%.1f");
            ImGui::Unindent();
        }
    }

    ImGui::Separator();
    ImGui::Spacing();

    // ── Validation ──
    bool paramsValid = false;
    if (isVmat) {
        paramsValid = !m_arcs.empty() && m_cpSpacing > 0.0f;
    } else if (m_gantryMode == 0) {
        int numGantryV = 0;
        if (m_gantryStep > 0.0f && m_gantryStop > m_gantryStart)
            numGantryV = static_cast<int>(std::ceil((m_gantryStop - m_gantryStart) / m_gantryStep));
        paramsValid = (numGantryV > 0);
    } else {
        int cnt = 0;
        { std::istringstream ss(m_gantryListBuf); double v; while (ss >> v) ++cnt; }
        paramsValid = (cnt > 0);
    }
    paramsValid = paramsValid &&
                  (kIsPhaseSpace[m_machineIdx] || m_bixelWidth > 0.0f) &&
                  (m_numFractions > 0);

    if (!paramsValid) {
        ImGui::TextColored(getThemeColors().failText, "Fix parameter errors above.");
    }

    // ── Create Plan button ──
    if (!paramsValid) ImGui::BeginDisabled();

    if (layout::primaryButton("Create Plan", layout::fullWidthButtonSize("Create Plan", 30))) {
        // A new plan starts without dose; existing doses keep their own plan
        m_state.startNewPlan();

        // Build config from UI values
        PlanConfig config;
        config.radiationMode = kRadiationModes[m_radiationModeIdx];
        config.machineName = kMachines[m_machineIdx];
        config.numFractions = m_numFractions;
        config.bixelWidth = m_bixelWidth;
        config.deliveryMode = isVmat ? DeliveryMode::VMAT : DeliveryMode::SMLC;

        if (isVmat) {
            config.vmat.arcs.clear();
            for (const auto& arc : m_arcs) {
                ArcSpec spec;
                spec.startAngle = arc.start; spec.stopAngle = arc.stop;
                spec.clockwise = arc.clockwise; spec.couchAngle = arc.couch;
                spec.collimatorAngle = arc.collimator;
                config.vmat.arcs.push_back(spec);
            }
            config.vmat.controlPointSpacingDeg = m_cpSpacing;
            config.vmat.optimizationSpacingDeg =
                VmatSettings::deriveOptimizationSpacingDeg(m_cpSpacing);
        } else if (m_gantryMode == 0) {
            config.gantryStart = m_gantryStart;
            config.gantryStep = m_gantryStep;
            config.gantryStop = m_gantryStop;
        } else {
            std::istringstream ss(m_gantryListBuf);
            double v;
            while (ss >> v) config.gantryAngles.push_back(v);
        }

        if (m_couchMode == 0) {
            config.couchStart = m_couchStart;
            config.couchStep = m_couchStep;
            config.couchStop = m_couchStop;
        } else {
            std::istringstream ss(m_couchListBuf);
            double v;
            while (ss >> v) config.couchAngles.push_back(v);
        }
        if (!isVmat) {
            std::istringstream ss(m_collimatorListBuf);
            double v;
            while (ss >> v) config.collimatorAngles.push_back(v);
        }

        m_isGeneratingStf = true;
        m_stfGenerationDone = false;
        m_state.taskRunning = true;

        m_stfThread = std::thread([this, config]() {
            auto start = std::chrono::steady_clock::now();
            try {
                auto result = PlanBuilder::build(config, m_state.patientData);
                m_state.plan = result.plan;
                if (result.stfProps) m_state.stfProps = result.stfProps;
                if (result.stf) m_state.stf = result.stf;
                m_planCreated = true;
                m_state.planJustCreated = true;

                const auto& stfP = m_state.plan->getStfProperties();
                if (m_state.plan->isVmat())
                    Logger::info("Plan created (VMAT): " +
                        std::to_string(ArcGeometry::controlPoints(config.vmat).size()) +
                        " control points, " + std::to_string(stfP.numOfBeams) +
                        " DAO seed beams, bixelWidth=" + std::to_string(config.bixelWidth) + "mm");
                else
                    Logger::info("Plan created: " + std::to_string(stfP.numOfBeams) +
                        " beams, bixelWidth=" + std::to_string(config.bixelWidth) + "mm");

                auto end = std::chrono::steady_clock::now();
                double elapsed = std::chrono::duration<double>(end - start).count();
                m_stfStatusMessage = "Plan created in " + std::to_string(elapsed).substr(0, 5) + "s";
            } catch (const std::exception& e) {
                Logger::error("Plan creation failed: " + std::string(e.what()));
                m_stfStatusMessage = "Error: " + std::string(e.what());
            }
            m_stfGenerationDone = true;
        });
    }

    if (!paramsValid) ImGui::EndDisabled();

    // Handle async STF generation completion
    if (m_isGeneratingStf) {
        ImGui::TextColored(getThemeColors().progressText, "Creating plan...");
        ImGui::ProgressBar(-1.0f * static_cast<float>(ImGui::GetTime()), ImVec2(-1, 0));

    }

    // Show plan status
    if (m_state.planCreated()) {
        ImGui::Spacing();
        if (m_state.plan == m_state.importedPlan)
            ImGui::TextColored(getThemeColors().phaseSpace, "Current plan: imported RTPLAN '%s'",
                               m_state.patientData->getImportedPlan()->label.c_str());
        if (m_state.isPhaseSpaceMachine()) {
            ImGui::TextColored(getThemeColors().passText, "Plan created.");
            ImGui::TextColored(getThemeColors().phaseSpace,
                "Phase-space machine: use the Phase Space panel to load beam data.");
        } else if (m_state.stfGenerated()) {
            ImGui::TextColored(getThemeColors().passText, "Plan created.");
            if (!m_stfStatusMessage.empty()) {
                ImGui::TextColored(getThemeColors().passText, "%s", m_stfStatusMessage.c_str());
            }
            // VMAT beams are built per DAO resolution (one per control point), not at plan creation.
            if (!m_state.plan->isVmat())
                ImGui::Text("Beams: %zu | Rays: %zu | Bixels: %zu",
                            m_state.stf->getCount(),
                            m_state.stf->getTotalNumOfRays(),
                            m_state.stf->getTotalNumOfBixels());
        } //else {
        //     ImGui::TextColored(getThemeColors().passText, "Plan created.");
        // }

        const auto& stfProps = m_state.plan->getStfProperties();
        if (m_state.plan->isVmat()) {
            const auto& vmat = m_state.plan->getVmatSettings();
            ImGui::Text("  Arcs: %zu | %zu control points (%g deg)", vmat.arcs.size(),
                        ArcGeometry::controlPoints(vmat).size(), vmat.controlPointSpacingDeg);
        } else {
            ImGui::Text("  Beams: %zu", stfProps.gantryAngles.size());
        }
        ImGui::Text("  Iso: (%.1f, %.1f, %.1f) mm",
                    stfProps.isoCenters[0][0],
                    stfProps.isoCenters[0][1],
                    stfProps.isoCenters[0][2]);
    }

    // ── Dose Calculation ──
    ImGui::Spacing();
    ImGui::Separator();
    ImGui::Spacing();

    const bool daoPlan = isVmat;
    if (daoPlan) {
        if (layout::accentHeader("Dose Settings (DAO)", ImGuiTreeNodeFlags_DefaultOpen)) {
            ImGui::SeparatorText("Dose Grid Resolution");
            ImGui::SetNextItemWidth(95.0f);
            ImGui::InputFloat("##daoRes0", &m_doseResolution[0], 0.0f, 0.0f, "%.2f");
            ImGui::SameLine();
            ImGui::SetNextItemWidth(95.0f);
            ImGui::InputFloat("##daoRes1", &m_doseResolution[1], 0.0f, 0.0f, "%.2f");
            ImGui::SameLine();
            ImGui::SetNextItemWidth(95.0f);
            ImGui::InputFloat("##daoRes2", &m_doseResolution[2], 0.0f, 0.0f, "%.2f");
            ImGui::SameLine();
            ImGui::TextUnformatted("mm");
            // Compute tuning is rarely touched: keep it behind a disclosure.
            if (ImGui::CollapsingHeader("Advanced (compute)##dao")) {
                ImGui::Indent();
                // CUDA is required for dose calculation; the CPU compute backend was removed.
                // Index maps to DoseComputeBackend via +1 (enum starts at the retired CPU value).
                static const char* kBackends[] = { "Auto", "CUDA" };
                layout::combo("Compute backend", &m_computeBackendIdx, kBackends, IM_ARRAYSIZE(kBackends));
                ImGui::SetNextItemWidth(120);
                ImGui::InputInt("GPU budget (MiB, 0=auto)", &m_gpuMemoryBudgetMiB);
                if (m_gpuMemoryBudgetMiB < 0) m_gpuMemoryBudgetMiB = 0;
                ImGui::SetNextItemWidth(120);
                ImGui::InputFloat("Fluence pixel (mm)", &m_fluencePixelMm, 0.0f, 0.0f, "%.1f");
                if (m_fluencePixelMm < 0.5f) m_fluencePixelMm = 0.5f;
                ImGui::Checkbox("Skip external/body voxels", &m_excludeExternal);
                ImGui::SetNextItemWidth(120);
                ImGui::InputInt("Threads (0=all)", &m_numThreads);
                if (m_numThreads < 0) m_numThreads = 0;
                ImGui::Unindent();
            }
            layout::nextStepHint("set the objectives in the Optimization workspace (F3) and run DAO.");
        }
        m_state.daoDose = {{static_cast<double>(m_doseResolution[0]), static_cast<double>(m_doseResolution[1]),
                            static_cast<double>(m_doseResolution[2])},
                           m_numThreads, m_excludeExternal, static_cast<double>(m_fluencePixelMm),
                           static_cast<DoseComputeBackend>(m_computeBackendIdx + 1),
                           static_cast<size_t>(m_gpuMemoryBudgetMiB)};
    } else if (layout::accentHeader("Dose Calculation", ImGuiTreeNodeFlags_DefaultOpen)) {
        bool canCalcDose = m_state.stfGenerated() && !m_state.isPhaseSpaceMachine();

        if (!m_state.stfGenerated()) {
            ImGui::TextDisabled("Create plan first to calculate dose.");
        }

        // Dose grid resolution
        if (canCalcDose && !m_isCalculatingDij) {
            ImGui::SeparatorText("Dose Grid Resolution");
            ImGui::SetNextItemWidth(95.0f);
            ImGui::InputFloat("##doseRes0", &m_doseResolution[0], 0.0f, 0.0f, "%.2f");
            ImGui::SameLine();
            ImGui::SetNextItemWidth(95.0f);
            ImGui::InputFloat("##doseRes1", &m_doseResolution[1], 0.0f, 0.0f, "%.2f");
            ImGui::SameLine();
            ImGui::SetNextItemWidth(95.0f);
            ImGui::InputFloat("##doseRes2", &m_doseResolution[2], 0.0f, 0.0f, "%.2f");
            ImGui::SameLine();
            ImGui::TextUnformatted("mm");

            ImGui::Spacing();
            ImGui::Separator();
            static const char* kEngines[] = { "Stored Dij (sparse matrix)", "Matrix-free (fluence convolution)" };
            layout::combo("Dose engine", &m_engineIdx, kEngines, IM_ARRAYSIZE(kEngines));
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Stored Dij: fastest optimization, memory grows with beams x bixels.\n"
                                  "Matrix-free: nothing proportional to the Dij is stored (about 24 B per voxel\n"
                                  "and beam); every iteration convolves the fluence of each beam instead.\n"
                                  "Use it for many beams (VMAT). Bixels diverge from the source in this mode.");
            const bool matrixFree = (m_engineIdx == 1);
            // Engine tuning is rarely touched; keep it behind a disclosure so
            // the panel shows mainly the grid resolution and the run button.
            if (ImGui::CollapsingHeader("Advanced (memory / speed)")) {
                ImGui::Indent();
                if (matrixFree) {
                    static const char* kBackends[] = { "Auto", "CUDA" };
                    layout::combo("Compute backend", &m_computeBackendIdx, kBackends, IM_ARRAYSIZE(kBackends));
                    ImGui::SetNextItemWidth(120);
                    ImGui::InputInt("GPU budget (MiB, 0=auto)", &m_gpuMemoryBudgetMiB);
                    if (m_gpuMemoryBudgetMiB < 0) m_gpuMemoryBudgetMiB = 0;
                    ImGui::SetNextItemWidth(120);
                    ImGui::InputFloat("Fluence pixel (mm)", &m_fluencePixelMm, 0.0f, 0.0f, "%.1f");
                    if (ImGui::IsItemHovered())
                        ImGui::SetTooltip("1.5 mm: about 1%% mean difference to the stored Dij.\n"
                                          "0.5 mm: about 0.1%%, but 9x the FFT cost.\nSnapped to an odd multiple of 0.5 mm.");
                    if (m_fluencePixelMm < 0.5f) m_fluencePixelMm = 0.5f;
                }

                if (!matrixFree) {
                ImGui::SetNextItemWidth(120);
                ImGui::InputFloat("Relative Threshold (%%)", &m_relativeThreshold, 0.0f, 0.0f, "%.4f");
                if (ImGui::IsItemHovered())
                    ImGui::SetTooltip("Discard entries below this %% of each bixel's max dose.\n"
                                      "Higher = less RAM, less accurate at depth.\n"
                                      "1%% is too coarse (about -15%% dose at 10 cm).\n"
                                      "Recommended: 0.01%%. Set 0 to disable.");

                ImGui::Checkbox("Skip external/body voxels", &m_excludeExternal);
                if (ImGui::IsItemHovered())
                    ImGui::SetTooltip("No Dij rows for voxels that are only in the body outline.\n"
                                      "Saves a lot of RAM; the final dose cube is recomputed\n"
                                      "directly after optimization. Objectives on the body\n"
                                      "structure will not work with this option.");

                ImGui::SetNextItemWidth(120);
                ImGui::InputFloat("Absolute Threshold", &m_absoluteThreshold, 0.0f, 0.0f, "%.1f");
                if (ImGui::IsItemHovered())
                    ImGui::SetTooltip("Discard dose entries below this value (Gy).\n"
                                      "Removes noise from far-field kernel tails.\n"
                                      "Recommended: 1e-6.");
                if (m_absoluteThreshold < 0.0f) m_absoluteThreshold = 0.0f;
                } else {
                    ImGui::Checkbox("Skip external/body voxels", &m_excludeExternal);
                }

                ImGui::SetNextItemWidth(120);
                ImGui::InputInt("Threads (0=all)", &m_numThreads);
                if (ImGui::IsItemHovered())
                    ImGui::SetTooltip("Number of OpenMP threads.\n"
                                      "0 = use all available CPU cores.");
                if (m_numThreads < 0) m_numThreads = 0;
                ImGui::Unindent();
            }
        }

        if (m_isCalculatingDij) {
            ImGui::TextColored(getThemeColors().progressText, "Calculating Dij...");
            if (m_dijTotalBeams > 0) {
                float progress = static_cast<float>(m_dijCurrentBeam) / static_cast<float>(m_dijTotalBeams);
                ImGui::ProgressBar(progress, ImVec2(-1, 0),
                    (std::to_string(m_dijCurrentBeam) + "/" + std::to_string(m_dijTotalBeams) + " beams").c_str());
            } else {
                ImGui::ProgressBar(-1.0f * static_cast<float>(ImGui::GetTime()), ImVec2(-1, 0));
            }

            if (ImGui::Button("Cancel", layout::fullWidthButtonSize("Cancel", 24))) {
                m_state.cancelFlag = true;
            }

        } else {
            if (!canCalcDose) ImGui::BeginDisabled();

            const char* calculateLabel = m_engineIdx == 1 ? "Build matrix-free model" : "Calculate Dij";
            if (layout::primaryButton(calculateLabel, layout::fullWidthButtonSize(calculateLabel, 30))) {
                m_state.resetDij();
                m_isCalculatingDij = true;
                m_dijCalcDone = false;
                m_state.cancelFlag = false;
                m_state.taskRunning = true;
                m_dijCurrentBeam = 0;
                m_dijTotalBeams = 0;

                m_dijThread = std::thread([this]() {
                    try {
                        m_state.plan->setDoseGridResolution({
                            static_cast<double>(m_doseResolution[0]),
                            static_cast<double>(m_doseResolution[1]),
                            static_cast<double>(m_doseResolution[2])});

                        DoseCalcPipelineOptions opts;
                        opts.resolution = {
                            static_cast<double>(m_doseResolution[0]),
                            static_cast<double>(m_doseResolution[1]),
                            static_cast<double>(m_doseResolution[2])};
                        opts.absoluteThreshold = static_cast<double>(m_absoluteThreshold);
                        opts.relativeThreshold = static_cast<double>(m_relativeThreshold) / 100.0;
                        opts.excludeExternal = m_excludeExternal;
                        opts.numThreads = m_numThreads;
                        opts.matrixFree = (m_engineIdx == 1);
                        opts.fluencePixelMm = static_cast<double>(m_fluencePixelMm);
                        opts.computeBackend = static_cast<DoseComputeBackend>(m_computeBackendIdx + 1);
                        opts.gpuMemoryBudgetMiB = static_cast<size_t>(m_gpuMemoryBudgetMiB);

                        auto result = DoseCalculationPipeline::run(
                            *m_state.plan, *m_state.stf, *m_state.patientData, opts,
                            [this](int current, int total) {
                                m_dijCurrentBeam = current;
                                m_dijTotalBeams = total;
                            },
                            &m_state.cancelFlag);

                        m_state.computeGrid = result.doseGrid;
                        m_state.dij = result.dij;
                        m_state.doseOp = result.doseOp;
                        // Legacy dij only: records CPU as the backend, which FinalDose maps to
                        // Auto (final dose is always CUDA per M5 policy). Removed with M4.
                        m_state.computeBackend = opts.matrixFree ? opts.computeBackend : DoseComputeBackend::CPU;
                        m_state.gpuMemoryBudgetMiB = opts.gpuMemoryBudgetMiB;
                        m_state.fluencePixelMm = opts.fluencePixelMm;
                        m_dijStatusMessage = !result.dij ? "Matrix-free model ready" :
                            result.cacheHit ? "Loaded from cache" :
                            "Computed (nnz=" + std::to_string(result.dij->getNumNonZeros()) + ")";
                        m_state.dijJustComputed = true;
                    } catch (const std::exception& e) {
                        Logger::error("Dij calculation failed: " + std::string(e.what()));
                        m_dijStatusMessage = "Error: " + std::string(e.what());
                    }

                    m_dijCalcDone = true;
                });
            }

            if (!canCalcDose) ImGui::EndDisabled();
        }

        // Show Dij status
        if (!m_state.dijComputed() && !m_isCalculatingDij && !m_dijStatusMessage.empty())
            ImGui::TextColored(getThemeColors().failText, "%s", m_dijStatusMessage.c_str());
        if (m_state.dijComputed()) {
            if (!m_dijStatusMessage.empty()) {
                ImGui::TextColored(getThemeColors().passText, "%s", m_dijStatusMessage.c_str());
            }
            if (m_state.dij) {
                ImGui::Text("Dij: %zu voxels x %zu bixels (nnz: %zu)",
                            m_state.dij->getNumVoxels(),
                            m_state.dij->getNumBixels(),
                            m_state.dij->getNumNonZeros());
            } else {
                ImGui::Text("Matrix-free: %zu voxels x %zu bixels",
                            m_state.doseOp->getNumVoxels(), m_state.doseOp->getNumBixels());
                if (const auto* doseOperator = dynamic_cast<const FluenceDoseOperator*>(m_state.doseOp.get())) {
                    const auto& model = doseOperator->model();
                    ImGui::Text("Backend: %s", model.usesCuda() ? "CUDA" : "CPU");
                    if (model.usesCuda()) ImGui::Text("GPU: %zu MiB | geometry %s",
                        model.cudaMemoryBytes() / (1024 * 1024), model.cudaGeometryResident() ? "resident" : "streamed");
                }
            }
        }
    }

    ImGui::End();
}

} // namespace optirad
