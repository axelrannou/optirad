#include "OptimizationPanel.hpp"
#include "../Layout.hpp"
#include "optimization/objectives/NormalTissueObjective.hpp"
#include <cstdio>
#include "Theme.hpp"
#include "optimization/ObjectiveBuilder.hpp"
#include "geometry/Structure.hpp"
#include "utils/Logger.hpp"
#include <imgui.h>
#include <cmath>
#include <sstream>
#include <algorithm>
#include <cfloat>

namespace optirad {

static const char* kObjectiveTypes[] = {
    "Squared Deviation", "Squared Overdose", "Squared Underdose", "MinDVH", "MaxDVH"
};

OptimizationPanel::OptimizationPanel(GuiAppState& state) : m_state(state), m_dao(state) {}

OptimizationPanel::~OptimizationPanel() {
    if (m_optThread.joinable()) m_optThread.join();
}

void OptimizationPanel::update() {
    m_dao.update();
    if (!m_isOptimizing || !m_optimizationDone.exchange(false)) return;

    if (m_optThread.joinable()) m_optThread.join();
    m_isOptimizing = false;
    m_state.taskRunning = false;

    if (m_pipelineResult.weights.empty()) return;
    m_state.optimizedWeights = std::move(m_pipelineResult.weights);

    if (m_pipelineResult.doseResult) {
        int optNum = m_state.nextOptimizationNumber();
        int doseId = m_state.doseStore.addDose(
            "Optimization #" + std::to_string(optNum),
            m_pipelineResult.doseResult,
            m_state.computeGrid);
        m_state.incrementOptimizationCount();

        m_state.cacheOptimization(doseId);
        {
            std::lock_guard<std::mutex> lock(m_iterMutex);
            m_displayCache[doseId] = {m_iterationLog, m_optStatusMessage};
        }

        m_state.syncSelectedDose();
        m_state.optimizationJustFinished = true;

        const auto* selectedDose = m_state.doseStore.getSelected();
        Logger::info("Max dose: " +
            std::to_string(selectedDose ? selectedDose->maxDoseGy : 0.0) + " Gy");
    }
}

void OptimizationPanel::render() {
    if (!m_visible) return;

    ImGui::Begin("Optimization", &m_visible, ImGuiWindowFlags_HorizontalScrollbar);

    const bool dao = m_state.directDao();
    if (dao ? !m_state.patientData : !m_state.doseOperatorReady()) {
        ImGui::TextDisabled(dao ? "Load a patient and create a plan first." : "Build the dose model first (Planning workspace) to enable optimization.");
        ImGui::End();
        return;
    }

    // Auto-restore display state when selected dose changes
    if (!m_isOptimizing) {
        int ver = m_state.doseStore.version();
        if (ver != m_doseVersion) {
            m_doseVersion = ver;
            // Save current display state for the previous optimization dose
            // (already saved on completion — only needed if user re-selects)

            // Restore display from cache for the active optimization dose
            int optId = m_state.activeOptDoseId;
            auto it = m_displayCache.find(optId);
            if (it != m_displayCache.end()) {
                std::lock_guard<std::mutex> lock(m_iterMutex);
                m_iterationLog = it->second.log;
                m_optStatusMessage = it->second.statusMessage;
            } else {
                std::lock_guard<std::mutex> lock(m_iterMutex);
                m_iterationLog.clear();
                m_optStatusMessage.clear();
            }
        }
    }

    // ── Initialize objectives from curated structure list ──
    // Only include clinically relevant structures with protocol-appropriate defaults.
    // User can still add/remove objectives via the table UI.
    // The template is only built once a prescription is known (no assumed dose).
    if (!m_objectivesInitialized && m_state.patientData && m_state.patientData->getStructureSet() &&
        templatePrescription() > 0.0) {
        buildTemplateObjectives();
    }

    // ── Objectives table ── (disabled while optimizing to avoid data races)
    const bool busy = m_isOptimizing || m_dao.running();
    if (busy) ImGui::BeginDisabled();
    if (layout::accentHeader("Objectives", ImGuiTreeNodeFlags_DefaultOpen)) {
        float structureWidth = ImGui::CalcTextSize("Structure").x;
        if (m_state.patientData && m_state.patientData->getStructureSet()) {
            const auto* ss = m_state.patientData->getStructureSet();
            for (size_t i = 0; i < ss->getCount(); ++i)
                if (const auto* s = ss->getStructure(i))
                    structureWidth = std::max(structureWidth, layout::comboWidth(s->getName().c_str()));
        }
        float typeWidth = 0.0f;
        for (const char* type : kObjectiveTypes)
            typeWidth = std::max(typeWidth, layout::comboWidth(type));
        float doseWidth = ImGui::CalcTextSize("Dose Gy").x;
        float volumeWidth = ImGui::CalcTextSize("Vol %").x;
        float weightWidth = ImGui::CalcTextSize("Weight").x;
        for (const auto& obj : m_objectives) {
            structureWidth = std::max(structureWidth, layout::comboWidth(obj.structureName.c_str()));
            doseWidth = std::max(doseWidth, layout::floatInputWidth(obj.doseValue));
            volumeWidth = std::max(volumeWidth, layout::floatInputWidth(obj.volumePct));
            weightWidth = std::max(weightWidth, layout::floatInputWidth(obj.weight));
        }
        layout::pushDenseTable();
        if (ImGui::BeginTable("ObjTable", 6,
                ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg | layout::contentTableFlags,
                layout::tableSize(m_objectives.size(), ImGui::GetFrameHeight()))) {
            ImGui::TableSetupColumn("Structure", ImGuiTableColumnFlags_WidthFixed, structureWidth);
            ImGui::TableSetupColumn("Type", ImGuiTableColumnFlags_WidthFixed, typeWidth);
            ImGui::TableSetupColumn("Dose Gy", ImGuiTableColumnFlags_WidthFixed, doseWidth);
            ImGui::TableSetupColumn("Vol %", ImGuiTableColumnFlags_WidthFixed, volumeWidth);
            ImGui::TableSetupColumn("Weight", ImGuiTableColumnFlags_WidthFixed, weightWidth);
            ImGui::TableSetupColumn("##del");
            ImGui::TableHeadersRow();

            int toRemove = -1;
            for (size_t i = 0; i < m_objectives.size(); ++i) {
                auto& obj = m_objectives[i];
                ImGui::TableNextRow();
                ImGui::PushID(static_cast<int>(i));

                ImGui::TableSetColumnIndex(0);
                ImGui::SetNextItemWidth(-FLT_MIN);
                if (m_state.patientData && m_state.patientData->getStructureSet()) {
                    const auto* ss = m_state.patientData->getStructureSet();
                    if (ImGui::BeginCombo("##struct", obj.structureName.c_str())) {
                        for (size_t si = 0; si < ss->getCount(); ++si) {
                            const auto* s = ss->getStructure(si);
                            if (!s) continue;
                            bool selected = (obj.structureName == s->getName());
                            if (ImGui::Selectable(s->getName().c_str(), selected)) {
                                obj.structureName = s->getName();
                            }
                            if (selected) ImGui::SetItemDefaultFocus();
                        }
                        ImGui::EndCombo();
                    }
                } else {
                    ImGui::TextUnformatted(obj.structureName.c_str());
                }

                ImGui::TableSetColumnIndex(1);
                ImGui::SetNextItemWidth(-FLT_MIN);
                ImGui::Combo("##type", &obj.typeIdx, kObjectiveTypes, IM_ARRAYSIZE(kObjectiveTypes));

                ImGui::TableSetColumnIndex(2);
                ImGui::SetNextItemWidth(-FLT_MIN);
                ImGui::InputFloat("##dose", &obj.doseValue, 0.0f, 0.0f, "%.1f");

                ImGui::TableSetColumnIndex(3);
                // Volume % only relevant for DVH objectives
                bool isDVH = (obj.typeIdx == 3 || obj.typeIdx == 4);
                if (isDVH) {
                    ImGui::SetNextItemWidth(-FLT_MIN);
                    ImGui::InputFloat("##vol", &obj.volumePct, 0.0f, 0.0f, "%.1f");
                    obj.volumePct = std::clamp(obj.volumePct, 0.0f, 100.0f);
                    const bool noEffect = (obj.typeIdx == 4 && obj.volumePct >= 100.0f) ||
                                          (obj.typeIdx == 3 && obj.volumePct <= 0.0f);
                    if (noEffect) {
                        ImGui::GetWindowDrawList()->AddRect(ImGui::GetItemRectMin(), ImGui::GetItemRectMax(),
                                                            IM_COL32(230, 60, 60, 255));
                        ImGui::SetItemTooltip(obj.typeIdx == 4
                            ? "No effect: 'at most 100%% above the dose' is always true.\nUse 0%% for a maximum dose (Eclipse Upper 0%%)."
                            : "No effect: 'at least 0%% above the dose' is always true.\nUse 100%% for a minimum dose (Eclipse Lower 100%%).");
                    } else {
                        ImGui::SetItemTooltip(obj.typeIdx == 4
                            ? "MaxDVH (Eclipse Upper): at most this %% of the volume above the dose.\n0%% = maximum dose."
                            : "MinDVH (Eclipse Lower): at least this %% of the volume at or above the dose.\n100%% = minimum dose.");
                    }
                } else {
                    ImGui::TextUnformatted("-");
                }

                ImGui::TableSetColumnIndex(4);
                ImGui::SetNextItemWidth(-FLT_MIN);
                ImGui::InputFloat("##w", &obj.weight, 0.0f, 0.0f, "%.1f");

                ImGui::TableSetColumnIndex(5);
                if (ImGui::SmallButton("X")) {
                    toRemove = static_cast<int>(i);
                }

                ImGui::PopID();
            }

            if (toRemove >= 0) {
                m_objectives.erase(m_objectives.begin() + toRemove);
            }

            ImGui::EndTable();
        }
        layout::popDenseTable();

        // Add objective button
        if (m_state.patientData && m_state.patientData->getStructureSet()) {
            ImGui::SetNextItemWidth(80);
            ImGui::InputFloat("Prescription (Gy)", &m_prescriptionGy, 0.0f, 0.0f, "%.1f");
            m_prescriptionGy = std::max(m_prescriptionGy, 0.0f);
            // Keep Rx-derived template rows in sync with the field: typing
            // "66" ends at 66, not at the intermediate "6".
            if (m_templateRx > 0.0 && std::abs(templatePrescription() - m_templateRx) > 1e-3) {
                rescaleTemplateRows(templatePrescription());
            }
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Prescription used by the Recommended template and the NTO.\n"
                                  "0 = use the plan prescription (template) / target lower objectives (NTO).");
            const char* rxSource = nullptr;
            const double templateRx = templatePrescription(&rxSource);
            if (templateRx > 0.0) {
                ImGui::TextDisabled("template Rx %.1f Gy (%s)", templateRx, rxSource);
            } else {
                ImGui::TextColored(getThemeColors().failText, "No prescription: enter it to use the template");
            }
            if (templateRx <= 0.0) ImGui::BeginDisabled();
            if (ImGui::Button("Recommended")) {
                m_objectives.clear();
                m_objectivesInitialized = false;
                m_nto = OptimizationConfig{}.nto;
            }
            if (templateRx <= 0.0) ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
                ImGui::SetTooltip("Replace the objectives and the NTO by the recommended template:\n"
                                  "PTV Lower D98%% >= Rx, Upper 0%% <= 105%% Rx, Squared Deviation Rx (priority 100 each),\n"
                                  "OAR protocol objectives and NTO priority 100 (1 mm, 105%% -> 60%%, 0.05/mm).\n"
                                  "Rx = Prescription (Gy) field, else the plan prescription.\n"
                                  "Disabled until one of them is set: no dose is assumed.");
            layout::sameLineIfFits(layout::framedTextWidth("+ Add Objective"));
            if (ImGui::Button("+ Add Objective")) {
                m_objectivesInitialized = true;   // manual objectives: don't add the template later
                ObjectiveConfig obj;
                const auto* ss = m_state.patientData->getStructureSet();
                if (ss->getCount() > 0 && ss->getStructure(0)) {
                    obj.structureName = ss->getStructure(0)->getName();
                }
                m_objectives.push_back(obj);
            }
        }
    }
    if (busy) ImGui::EndDisabled();

    // ── Optimizer settings ──
    ImGui::Spacing();
    if (busy) ImGui::BeginDisabled();
    if (layout::accentHeader("Optimizer Settings")) {
        if (!dao) {
            ImGui::InputInt("Max Iterations", &m_maxIterations);
            if (m_maxIterations < 1) m_maxIterations = 1;
            ImGui::InputFloat("Tolerance", &m_tolerance, 1e-7f, 1e-4f, "%.7f");
        }
        renderNto();
        ImGui::Separator();
        if (dao) {
            ImGui::TextUnformatted("Direct Aperture Optimization (VMAT)");
            m_dao.renderSettings();
        } else {
        ImGui::TextUnformatted("Fluence Smoothing & Regularization");
        ImGui::Checkbox("Spatial Smoothing", &m_smoothingEnabled);
        if (!m_smoothingEnabled) ImGui::BeginDisabled();
        ImGui::InputFloat("Smoothing Weight", &m_spatialSmoothingWeight, 0.001f, 0.01f, "%.4f");
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("Quadratic difference penalty between adjacent bixels.\n"
                              "Higher values produce smoother fluence maps.\n"
                              "Typical range: 0.01 - 1.0");
        if (!m_smoothingEnabled) ImGui::EndDisabled();

        ImGui::Checkbox("L2 Regularization", &m_l2RegEnabled);
        if (!m_l2RegEnabled) ImGui::BeginDisabled();
        ImGui::InputFloat("L2 Weight", &m_l2RegWeight, 0.0001f, 0.001f, "%.4f");
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("Tikhonov regularization: penalizes large individual bixel weights.\n"
                              "Typical range: 0.0001 - 0.01");
        if (!m_l2RegEnabled) ImGui::EndDisabled();

        ImGui::Checkbox("Total MU Penalty (L1)", &m_l1RegEnabled);
        if (!m_l1RegEnabled) ImGui::BeginDisabled();
        ImGui::InputFloat("L1 Weight", &m_l1RegWeight, 0.001f, 0.01f, "%.4f");
        if (ImGui::IsItemHovered())
            ImGui::SetTooltip("Penalizes total monitor units. Reduces scatter/leakage radiation.\n"
                              "Typical range: 0.001 - 0.1");
        if (!m_l1RegEnabled) ImGui::EndDisabled();
        }
    }
    if (busy) ImGui::EndDisabled();

    ImGui::Separator();
    ImGui::Spacing();

    // ── Run Optimization button ──
    if (dao && m_dao.running()) {
        m_dao.renderStatus();
    } else if (m_isOptimizing) {
        ImGui::TextColored(getThemeColors().progressText, "Optimizing...");
        if (m_maxIterations > 0) {
            int curIter = m_currentIteration.load();
            float progress = static_cast<float>(curIter) / static_cast<float>(m_maxIterations);
            ImGui::ProgressBar(progress, ImVec2(-1, 0),
                ("Iteration " + std::to_string(curIter) + " / " + std::to_string(m_maxIterations)).c_str());
        }

        // Live iteration stats
        {
            int iter = m_currentIteration.load();
            if (iter > 0) {
                double obj = m_currentObjective.load();
                double grad = m_currentProjGrad.load();
                double imp = m_currentImprovement.load();
                char buf[256];
                snprintf(buf, sizeof(buf), "Iter %d | Obj: %.3e | Grad: %.2e | %.1f%% imp",
                         iter, obj, grad, imp);
                ImGui::Text("%s", buf);
            }
        }

        {
            std::lock_guard<std::mutex> lock(m_iterMutex);
            renderConvergenceCurve(m_iterationLog);
        }

    } else {
        // Optimization should be possible only when PTV constraints are present to avoid meaningless runs.
        bool canOptimize = (dao ? m_state.stf != nullptr : m_state.doseOperatorReady()) && !m_objectives.empty() &&
                          m_state.patientData && m_state.patientData->getStructureSet() &&
                          std::any_of(m_objectives.begin(), m_objectives.end(),
                                      [this](const ObjectiveConfig& obj) {
                                          const auto* s = m_state.patientData->getStructureSet()
                                              ->getStructureByName(obj.structureName);
                                          return s && s->isTarget();
                                      });
        if (!canOptimize) {
            ImGui::TextColored(getThemeColors().failText, "No valid PTV constraints.");
        } else if (prescription() <= 0.0) {
            canOptimize = false;
            ImGui::TextColored(getThemeColors().failText, "No prescription: set Prescription (Gy).");
        } else {
            ImGui::TextDisabled("Prescription for the NTO: %.1f Gy", prescription());
        }
        if (!canOptimize) ImGui::BeginDisabled();

        if (dao) {
            const bool taskBusy = m_state.taskRunning;
            if (taskBusy) ImGui::BeginDisabled();
            if (layout::primaryButton("Run DAO", layout::fullWidthButtonSize("Run DAO", 30))) {
                double prescriptionDose = 0.0;
                auto specs = buildSpecs(prescriptionDose);
                OptimizationConfig config;
                config.targetDose = prescriptionDose;
                config.nto = m_nto;
                m_dao.start(std::move(specs), config);
            }
            if (taskBusy) ImGui::EndDisabled();
        } else if (layout::primaryButton("Run Optimization", layout::fullWidthButtonSize("Run Optimization", 30))) {
            // Join any previous thread before starting a new one
            if (m_optThread.joinable()) m_optThread.join();

            m_state.resetOptimization();
            m_isOptimizing = true;
            m_optimizationDone = false;
            m_state.taskRunning = true;
            m_currentIteration = 0;
            m_currentObjective = 0.0;
            m_currentProjGrad = 0.0;
            m_currentImprovement = 0.0;
            {
                std::lock_guard<std::mutex> lock(m_iterMutex);
                m_iterationLog.clear();
            }

            // Snapshot objectives to avoid data race with render thread
            auto objectivesCopy = m_objectives;
            int maxIter = m_maxIterations;
            float tolerance = m_tolerance;
            NtoSettings nto = m_nto;
            bool smoothingEnabled = m_smoothingEnabled;
            float spatialSmoothingWeight = m_spatialSmoothingWeight;
            bool l2RegEnabled = m_l2RegEnabled;
            float l2RegWeight = m_l2RegWeight;
            bool l1RegEnabled = m_l1RegEnabled;
            float l1RegWeight = m_l1RegWeight;

            const double rx = prescription();
            m_optThread = std::thread([this, objectivesCopy, maxIter, tolerance,
                                       nto, rx,
                                       smoothingEnabled, spatialSmoothingWeight,
                                       l2RegEnabled, l2RegWeight,
                                       l1RegEnabled, l1RegWeight]() {
                try {
                    const auto& ctGrid = m_state.patientData->getGrid();
                    const auto& doseGrid = *m_state.computeGrid;

                    // Convert GUI objectives to ObjectiveSpecs
                    std::vector<ObjectiveSpec> specs;
                    for (const auto& cfg : objectivesCopy) {
                        ObjectiveSpec spec;
                        spec.structurePattern = cfg.structureName;
                        spec.exactMatch = true;
                        spec.typeIdx = cfg.typeIdx;
                        spec.doseValue = static_cast<double>(cfg.doseValue);
                        spec.weight = static_cast<double>(cfg.weight);
                        spec.volumePct = static_cast<double>(cfg.volumePct);
                        specs.push_back(spec);
                    }

                    auto objectives = ObjectiveBuilder::buildFromSpecs(
                        specs, *m_state.patientData, ctGrid, doseGrid);

                    const double prescriptionDose = rx;
                    OptimizationConfig config;
                    config.maxIterations = maxIter;
                    config.tolerance = static_cast<double>(tolerance);
                    config.targetDose = prescriptionDose;
                    config.nto = nto;
                    config.spatialSmoothingWeight = smoothingEnabled ? static_cast<double>(spatialSmoothingWeight) : 0.0;
                    config.l2RegWeight = l2RegEnabled ? static_cast<double>(l2RegWeight) : 0.0;
                    config.l1RegWeight = l1RegEnabled ? static_cast<double>(l1RegWeight) : 0.0;
                    config.finalDose.pixelMm = m_state.fluencePixelMm;
                    config.finalDose.backend = m_state.computeBackend;
                    config.finalDose.gpuMemoryBudgetMiB = m_state.gpuMemoryBudgetMiB;

                    // Store prescribed dose in plan (single source of truth)
                    if (m_state.plan) {
                        m_state.plan->setPrescribedDose(config.targetDose);
                    }
                    m_state.optimizationSpecs = specs;
                    m_state.optimizationConfig = config;

                    m_pipelineResult = OptimizationPipeline::runWithObjectives(
                        *m_state.doseOp, config, std::move(objectives),
                        *m_state.patientData, doseGrid,
                        [this](const IterationInfo& info) {
                            m_currentIteration.store(info.iteration);
                            m_currentObjective.store(info.objective);
                            m_currentProjGrad.store(info.projGradNorm);
                            m_currentImprovement.store(info.improvement);
                            std::lock_guard<std::mutex> lock(m_iterMutex);
                            m_iterationLog.push_back(info);
                        },
                        m_state.stf ? m_state.stf.get() : nullptr,
                        m_state.plan.get());

                    m_optStatusMessage = (m_pipelineResult.converged ? "Converged" : "Max iter reached") +
                        std::string(" in ") + std::to_string(m_pipelineResult.iterations) +
                        " iterations | Obj=" + std::to_string(m_pipelineResult.finalObjective);
                } catch (const std::exception& e) {
                    Logger::error("Optimization failed: " + std::string(e.what()));
                    m_optStatusMessage = "Error: " + std::string(e.what());
                }

                m_optimizationDone = true;
            });
        }

        if (!canOptimize) ImGui::EndDisabled();
    }

    // ── Status ──
    if (dao) {
        if (!m_dao.running()) m_dao.renderStatus();
        m_dao.renderProgress();
    } else if (m_state.optimizationDone()) {
        ImGui::Spacing();
        ImGui::TextColored(getThemeColors().passText, "%s", m_optStatusMessage.c_str());
        if (m_state.doseResult) {
            const auto* selectedDose = m_state.doseStore.getSelected();
            double maxDose = selectedDose ? selectedDose->maxDoseGy : 0.0;
            double meanDose = selectedDose ? selectedDose->meanDoseGy : 0.0;
            ImGui::Text("Max dose: %.2f Gy | Mean dose: %.2f Gy",
                maxDose, meanDose);
        }
        // Use cached log for the selected optimization (not the live m_iterationLog)
        {
            int optId = m_state.activeOptDoseId;
            auto cacheIt = m_displayCache.find(optId);
            if (cacheIt != m_displayCache.end()) {
                renderConvergenceCurve(cacheIt->second.log);
            } else {
                std::lock_guard<std::mutex> lock(m_iterMutex);
                renderConvergenceCurve(m_iterationLog);
            }
        }
    }

    ImGui::End();
}

std::vector<ObjectiveSpec> OptimizationPanel::buildSpecs(double& prescriptionDose) const {
    std::vector<ObjectiveSpec> specs;
    prescriptionDose = 0.0;
    const auto* ss = m_state.patientData->getStructureSet();
    for (const auto& cfg : m_objectives) {
        ObjectiveSpec spec;
        spec.structurePattern = cfg.structureName;
        spec.exactMatch = true;
        spec.typeIdx = cfg.typeIdx;
        spec.doseValue = static_cast<double>(cfg.doseValue);
        spec.weight = static_cast<double>(cfg.weight);
        spec.volumePct = static_cast<double>(cfg.volumePct);
        specs.push_back(spec);
    }
    prescriptionDose = prescription();
    return specs;
}

// Builds the curated recommended template at the current template Rx. Rows
// whose dose derives from Rx carry their dose/Rx ratio so prescription edits
// rescale them live (see rescaleTemplateRows).
void OptimizationPanel::buildTemplateObjectives() {
    const auto* ss = m_state.patientData ? m_state.patientData->getStructureSet() : nullptr;
    if (!ss) return;
    const double rxD = templatePrescription();
    if (rxD <= 0.0) return;
    const float rx = static_cast<float>(rxD);
    m_objectives.clear();

    // Curated default objectives: structure name pattern -> {typeIdx, dose, weight, volPct}
    struct DefaultObjective {
        std::string namePattern;  // exact match or substring
        bool exactMatch;          // true = exact, false = contains
        int typeIdx;              // 0=SqDev 1=SqOver 2=SqUnder 3=MinDVH 4=MaxDVH
        float doseValue;
        float weight;
        float volumePct;
    };

    std::vector<DefaultObjective> defaults = {
        // Lungs: MaxDVH V20 <= 30%; MLD is evaluated separately.
        {"Poumon_D",          true,  4,  20.0f, 150.0f, 30.0f},
        {"Poumon_G",          true,  4,  20.0f, 150.0f, 30.0f},
        // Heart: MaxDVH V40 < 30%
        {"Coeur",             true,  4,  40.0f,  50.0f, 30.0f},
        // Esophagus: MaxDVH V50 < 30%
        {"Oesophage",         true,  4,  50.0f,  50.0f, 30.0f},
        // Spinal cord: MaxDVH V45Gy <= 0%
        {"Canal_Medullaire",  true,  4,  45.0f, 150.0f,  0.0f},
    };

    for (size_t i = 0; i < ss->getCount(); ++i) {
        const auto* s = ss->getStructure(i);
        if (!s) continue;

        std::string name = s->getName();

        if (s->getType() == "PTV") {
            // Tested template (patient1 VMAT DAO ~ Eclipse homogeneity), all priorities 100 (volume-normalized):
            // Lower D98% >= Rx, Upper 0% <= 105% Rx (caps the maximum) and Squared Deviation to Rx, which
            // makes the target dose homogeneous.
            ObjectiveConfig obj;
            obj.structureName = name;
            obj.weight = 100.0f;
            obj.typeIdx = 3;        // MinDVH
            obj.doseValue = rx;
            obj.volumePct = 98.0f;
            obj.templateRatio = 1.0f;
            m_objectives.push_back(obj);
            obj.typeIdx = 4;        // MaxDVH
            obj.doseValue = 1.05f * rx;
            obj.volumePct = 0.0f;
            obj.templateRatio = 1.05f;
            m_objectives.push_back(obj);
            obj.typeIdx = 0;        // Squared Deviation
            obj.doseValue = rx;
            obj.templateRatio = 1.0f;
            m_objectives.push_back(obj);
        }

        for (const auto& def : defaults) {
            bool match = def.exactMatch
                ? (name == def.namePattern)
                : (name.find(def.namePattern) != std::string::npos);

            if (match) {
                ObjectiveConfig obj;
                obj.structureName = name;
                obj.typeIdx = def.typeIdx;
                obj.doseValue = def.doseValue;
                obj.weight = def.weight;
                obj.volumePct = def.volumePct;
                m_objectives.push_back(obj);
            }
        }
    }
    m_objectivesInitialized = true;
    m_templateRx = rxD;
}

// Rescales Rx-derived template rows to the new prescription. A row is only
// touched while its dose still equals templateRatio * the Rx it was built
// with, so manually edited doses (and deleted or added rows) are preserved.
void OptimizationPanel::rescaleTemplateRows(double newRx) {
    for (auto& obj : m_objectives) {
        if (obj.templateRatio <= 0.0f) continue;
        const float expected = obj.templateRatio * static_cast<float>(m_templateRx);
        if (std::abs(obj.doseValue - expected) < 0.05f) {
            obj.doseValue = obj.templateRatio * static_cast<float>(newRx);
        }
    }
    m_templateRx = newRx;
}

double OptimizationPanel::templatePrescription(const char** source) const {
    if (m_prescriptionGy > 0.0f) {
        if (source) *source = "Prescription field";
        return m_prescriptionGy;
    }
    if (m_state.plan && m_state.plan->getPrescribedDose() > 0.0) {
        if (source) *source = "plan prescription";
        return m_state.plan->getPrescribedDose();
    }
    if (source) *source = "none";
    return 0.0;
}

double OptimizationPanel::prescription() const {
    if (m_prescriptionGy > 0.0f) return m_prescriptionGy;
    if (!m_state.patientData || !m_state.patientData->getStructureSet()) return 0.0;
    const auto* ss = m_state.patientData->getStructureSet();
    double lower = 0.0, any = 0.0;
    for (const auto& cfg : m_objectives) {
        const auto* structure = ss->getStructureByName(cfg.structureName);
        if (!structure || !structure->isTarget()) continue;
        any = std::max(any, static_cast<double>(cfg.doseValue));
        if (cfg.typeIdx == 0 || cfg.typeIdx == 2 || cfg.typeIdx == 3) lower = std::max(lower, static_cast<double>(cfg.doseValue));
    }
    return lower > 0.0 ? lower : any;
}

void OptimizationPanel::renderNto() {
    ImGui::TextUnformatted("Normal Tissue Objective (NTO)");
    ImGui::Checkbox("Use NTO", &m_nto.enabled);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Upper dose limit on the body outside the targets that falls off with the distance\n"
                          "from the target border (Eclipse NTO). Hot spots inside targets need Upper objectives.");
    const double rx = prescription();
    if (rx > 0.0) ImGui::TextDisabled("NTO percentages refer to Rx = %.1f Gy", rx);
    else ImGui::TextDisabled("NTO Rx: no prescription");
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Prescription (Gy) field above the objectives; if 0, the highest lower objective on a\n"
                          "target (MinDVH / Squared Deviation / Underdose). Target upper objectives are ignored.");
    if (!m_nto.enabled) ImGui::BeginDisabled();
    auto inputDouble = [](const char* label, double& value, const char* format, double minValue, const char* tip) {
        float v = static_cast<float>(value);
        ImGui::SetNextItemWidth(120);
        ImGui::InputFloat(label, &v, 0.0f, 0.0f, format);
        value = std::max(static_cast<double>(v), minValue);
        if (ImGui::IsItemHovered()) ImGui::SetTooltip("%s", tip);
    };
    inputDouble("Priority", m_nto.priority, "%.0f", 0.0, "Weight of the NTO against the other objectives.");
    inputDouble("Distance from target border (mm)", m_nto.distanceFromTargetMm, "%.1f", 0.0,
                "The limit stays at the start dose up to this distance.");
    inputDouble("Start dose (%)", m_nto.startDosePct, "%.1f", 0.0, "Limit at the target border, % of prescription.");
    inputDouble("End dose (%)", m_nto.endDosePct, "%.1f", 0.0, "Limit far from the target, % of prescription.");
    inputDouble("Fall-off (/mm)", m_nto.fallOffPerMm, "%.3f", 0.0,
                "Exponential fall-off rate from the start dose towards the end dose.");
    if (!m_nto.enabled) ImGui::EndDisabled();
}

void OptimizationPanel::renderConvergenceCurve(const std::vector<IterationInfo>& log) {
    if (log.size() < 2) return;

    const auto& tc = getThemeColors();
    auto vecToCol32 = [](const ImVec4& v) {
        return IM_COL32(
            static_cast<int>(v.x * 255),
            static_cast<int>(v.y * 255),
            static_cast<int>(v.z * 255),
            static_cast<int>(v.w * 255));
    };

    // Compute log10 of objectives and axis ranges
    float minLogObj = std::numeric_limits<float>::max();
    float maxLogObj = std::numeric_limits<float>::lowest();
    int maxIter = 0;
    std::vector<float> logObjs(log.size());
    for (size_t i = 0; i < log.size(); ++i) {
        float v = (log[i].objective > 0) ? std::log10(static_cast<float>(log[i].objective)) : 0.0f;
        logObjs[i] = v;
        minLogObj = std::min(minLogObj, v);
        maxLogObj = std::max(maxLogObj, v);
        maxIter = std::max(maxIter, log[i].iteration);
    }
    // Pad Y-axis slightly
    float yRange = maxLogObj - minLogObj;
    if (yRange < 0.5f) yRange = 0.5f;
    minLogObj -= yRange * 0.05f;
    maxLogObj += yRange * 0.05f;
    yRange = maxLogObj - minLogObj;

    // Canvas layout
    const float canvasHeight = 180.0f;
    ImVec2 canvasSize(ImGui::GetContentRegionAvail().x, canvasHeight);
    canvasSize.x = std::max(canvasSize.x, 200.0f);

    const float marginLeft = 60.0f;
    const float marginBottom = 25.0f;
    const float marginTop = 10.0f;
    const float marginRight = 10.0f;

    ImVec2 canvasPos = ImGui::GetCursorScreenPos();
    ImVec2 plotOrigin(canvasPos.x + marginLeft, canvasPos.y + marginTop);
    ImVec2 plotSize(canvasSize.x - marginLeft - marginRight,
                    canvasSize.y - marginTop - marginBottom);

    ImDrawList* dl = ImGui::GetWindowDrawList();

    // Background
    dl->AddRectFilled(
        plotOrigin,
        ImVec2(plotOrigin.x + plotSize.x, plotOrigin.y + plotSize.y),
        vecToCol32(tc.dvhBackground));

    // Grid lines and labels
    constexpr int kGridLines = 5;
    for (int i = 0; i <= kGridLines; ++i) {
        float frac = static_cast<float>(i) / kGridLines;

        // Horizontal grid (objective axis)
        float y = plotOrigin.y + plotSize.y - frac * plotSize.y;
        dl->AddLine(
            ImVec2(plotOrigin.x, y),
            ImVec2(plotOrigin.x + plotSize.x, y),
            vecToCol32(tc.dvhGrid));
        float val = minLogObj + frac * yRange;
        char buf[32];
        snprintf(buf, sizeof(buf), "1e%.0f", val);
        dl->AddText(ImVec2(plotOrigin.x - 55, y - 7), vecToCol32(tc.dvhLabel), buf);

        // Vertical grid (iteration axis)
        float x = plotOrigin.x + frac * plotSize.x;
        dl->AddLine(
            ImVec2(x, plotOrigin.y),
            ImVec2(x, plotOrigin.y + plotSize.y),
            vecToCol32(tc.dvhGrid));
        int iterLabel = static_cast<int>(frac * maxIter);
        snprintf(buf, sizeof(buf), "%d", iterLabel);
        ImVec2 textSize = ImGui::CalcTextSize(buf);
        float textX = x - textSize.x * 0.5f;
        textX = std::clamp(textX, plotOrigin.x, plotOrigin.x + plotSize.x - textSize.x);

        dl->AddText(ImVec2(textX, plotOrigin.y + plotSize.y + 5),
                    vecToCol32(tc.dvhLabel), buf);
            }

    // Border
    dl->AddRect(
        plotOrigin,
        ImVec2(plotOrigin.x + plotSize.x, plotOrigin.y + plotSize.y),
        vecToCol32(tc.dvhBorder));

    // Draw the objective curve
    ImU32 lineColor = vecToCol32(tc.progressText);
    for (size_t i = 1; i < log.size(); ++i) {
        float x0 = plotOrigin.x + (static_cast<float>(log[i-1].iteration) / maxIter) * plotSize.x;
        float y0 = plotOrigin.y + plotSize.y - ((logObjs[i-1] - minLogObj) / yRange) * plotSize.y;
        float x1 = plotOrigin.x + (static_cast<float>(log[i].iteration) / maxIter) * plotSize.x;
        float y1 = plotOrigin.y + plotSize.y - ((logObjs[i] - minLogObj) / yRange) * plotSize.y;
        dl->AddLine(ImVec2(x0, y0), ImVec2(x1, y1), lineColor, 2.0f);
    }

    // Reserve canvas space
    ImGui::Dummy(canvasSize);
}

} // namespace optirad
