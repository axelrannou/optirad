#include "ImportedPlanDoseView.hpp"
#include "../Layout.hpp"
#include "Theme.hpp"
#include "core/workflow/ImportedPlanConverter.hpp"
#include "core/workflow/PlanAnalysis.hpp"
#include "core/workflow/PlanBuilder.hpp"
#include "utils/Logger.hpp"
#include <imgui.h>
#include <chrono>
#include <cstdio>
#if defined(__gnu_linux__)
#include <malloc.h>  // malloc_trim (glibc extension)
#endif

namespace optirad {

ImportedPlanDoseView::ImportedPlanDoseView(GuiAppState& state) : m_state(state) {}

ImportedPlanDoseView::~ImportedPlanDoseView() {
    if (m_thread.joinable()) m_thread.join();
}

void ImportedPlanDoseView::installImported(GuiAppState& state, int importedDoseId) {
    const ImportedPlan* imported = state.patientData ? state.patientData->getImportedPlan() : nullptr;
    if (!imported || imported->beams.empty()) return;
    try {
        installPrepared(state, importedDoseId, prepareImported(state.patientData, *imported));
    } catch (const std::exception& e) {
        Logger::error("RTPLAN plan could not be built: " + std::string(e.what()));
    }
    state.syncSelectedDose();
}

ImportedPlanDoseView::PreparedPlan ImportedPlanDoseView::prepareImported(std::shared_ptr<PatientData> patient,
                                                                         const ImportedPlan& imported) {
    const auto start = std::chrono::steady_clock::now();
    PreparedPlan prepared;
    PlanConfig config;
    ImportedPlanConverter::applyToPlanConfig(imported, config);
    if (const auto& rtDoseGrid = patient->getImportedDoseGridResolution())
        config.doseGridResolution = *rtDoseGrid;
    auto& built = prepared.built;
    built = PlanBuilder::build(config, patient);
    for (const auto& w : ImportedPlanConverter::validate(imported, built.plan->getMachine()))
        Logger::warn("RTPLAN: " + w);

    auto& delivery = prepared.delivery;
    auto& segments = prepared.segments;
    if (imported.hasArcs()) {
        const auto mismatches = ImportedPlanConverter::arcPlanMismatches(imported, *built.plan);
        if (!mismatches.empty())
            throw std::runtime_error(mismatches.front());
        delivery = std::make_shared<ArcPipelineResult>(ArcPipeline::prepareSequence(
            ImportedPlanConverter::toArcSequence(imported, *built.plan), *built.plan, *patient));
    } else {
        segments = ImportedPlanConverter::toLeafSequences(imported, *built.plan);
        const size_t beams = built.stf ? built.stf->getCount() : 0;
        if (segments.size() != beams) {
            Logger::warn("RTPLAN: " + std::to_string(segments.size()) + " static beam(s) but " +
                         std::to_string(beams) + " plan beam(s); delivery not shown");
            segments.clear();
        }
    }

    const double s = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    Logger::info("RTPLAN '" + imported.label + "' prepared in " + std::to_string(s).substr(0, 5) + " s");
    return prepared;
}

void ImportedPlanDoseView::installPrepared(GuiAppState& state, int importedDoseId, PreparedPlan prepared) {
    auto& built = prepared.built;
    auto& delivery = prepared.delivery;
    auto& segments = prepared.segments;
    state.switchToPlan(nullptr);
    state.plan = built.plan;
    state.stfProps = built.stfProps;
    state.stf = built.stf;
    state.workingPlan = built.plan;
    state.importedPlan = built.plan;
    state.importedDelivery = delivery;
    state.importedSequences = segments;
    if (const DoseEntry* entry = state.doseStore.getEntry(state.doseStore.getSelectedIdx());
        entry && entry->id == importedDoseId) {
        if (delivery) {
            auto withDose = std::make_shared<ArcPipelineResult>(*delivery);
            withDose->dose = entry->dose;
            state.arcCache[importedDoseId] = {withDose, -1};
        }
        if (!segments.empty())
            state.seqCache[importedDoseId].sequences = segments;
        state.dosePlans[importedDoseId] = built.plan;
    }
    state.syncSelectedDose();
}

void ImportedPlanDoseView::render(const GuiAppState::DaoDoseSettings& dose) {
    const ImportedPlan* imported = m_state.patientData ? m_state.patientData->getImportedPlan() : nullptr;

    // The calibration state belongs to the patient it was estimated for. A new patient (or a reloaded
    // one: the shared_ptr identity changes on every import) invalidates it, so a factor from patient A
    // can never be shown - or applied - against patient B's RTDOSE. (While the worker runs, imports
    // are blocked by taskRunning, so the worker's writes to m_calib/m_gate cannot race this reset.)
    if (!m_running && m_state.patientData.get() != m_calibPatient) {
        m_calibPatient = m_state.patientData.get();
        m_calib.reset();
        m_gate.reset();
        m_pendingScaled.reset();
        m_lastApplied = false;
        m_appliedFactor = 1.0;
        m_lastUnscaledId = -1;
        m_lastScaledId = -1;
        m_lastScaledSourceId = -1;
        m_lastScaledFactor = 0.0;
        m_scaleHint = false;
    }

    if (!imported || imported->beams.empty()) return;

    if (!m_state.importedPlan) {
        ImGui::TextColored(getThemeColors().failText, "No plan could be built from the RTPLAN (see the log).");
    } else if (!imported->hasArcs()) {
        ImGui::TextDisabled("%s", m_state.importedSequences.empty()
            ? "Static-beam RTPLAN: its segments could not be matched to the plan beams (see the log)."
            : "Static-beam RTPLAN: segments shown in Leaf Sequencing, BEV and playback; dose recompute from "
              "segments is not supported yet.");
    } else {
        const auto& rtDoseGrid = m_state.patientData->getImportedDoseGridResolution();
        if (rtDoseGrid) {
            char label[128];
            snprintf(label, sizeof(label), "RTDOSE grid (%.2f x %.2f x %.2f mm)",
                     (*rtDoseGrid)[0], (*rtDoseGrid)[1], (*rtDoseGrid)[2]);
            ImGui::Checkbox(label, &m_useRtDoseGrid);
            if (ImGui::IsItemHovered())
                ImGui::SetTooltip("Off: the dose grid resolution of the DAO dose settings.");
        }

        const bool busy = m_running || m_state.taskRunning || !m_state.importedDelivery;
        const char* label = "Compute dose from RTPLAN leaves";
        if (busy) ImGui::BeginDisabled();
        if (ImGui::Button(label, layout::fullWidthButtonSize(label, 30))) start(dose);
        if (busy) ImGui::EndDisabled();
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip("New dose: the delivered dose of the RTPLAN's own leaf positions and MU,\n"
                              "without optimization, computed with the %s machine model.",
                              m_state.importedPlan->getMachine().getName().c_str());
    }

    if (m_running) {
        {
            std::lock_guard<std::mutex> lock(m_mutex);
            ImGui::TextColored(getThemeColors().progressText, "%s...", m_stage.c_str());
        }
        ImGui::ProgressBar(-1.0f * static_cast<float>(ImGui::GetTime()), ImVec2(-1, 0));
        if (m_done) {
            m_thread.join();
            m_running = false;
            m_done = false;
            m_state.taskRunning = false;
            if (m_pending && m_pendingPlan == m_state.importedPlan) {
                const std::string base = "RTPLAN " +
                    (imported->label.empty() ? std::string("dose") : imported->label) + " (recomputed)";
                // m_pending is always the UNSCALED result; when the scaling was applied, m_pendingScaled
                // holds the scaled copy and is installed second, so it ends up selected. The unscaled
                // cube stays selectable (views, gamma, DVH) next to the one the user opted into.
                const int doseId = m_state.doseStore.addDose(base, m_pending->dose, m_pendingGrid);
                m_state.dosePlans[doseId] = m_pendingPlan;
                m_state.arcCache[doseId] = {m_pending, -1};
                m_state.invalidateStatsCache(doseId);
                m_lastUnscaledId = doseId;
                if (m_pendingScaled) {
                    char scaledName[160];
                    snprintf(scaledName, sizeof(scaledName), "%s scaled x%.4f", base.c_str(),
                             m_appliedFactor);
                    const int scaledId = m_state.doseStore.addDose(scaledName, m_pendingScaled->dose,
                                                                   m_pendingGrid);
                    m_state.dosePlans[scaledId] = m_pendingPlan;
                    m_state.arcCache[scaledId] = {m_pendingScaled, -1};
                    m_state.invalidateStatsCache(scaledId);
                    m_lastApplied = true;
                    m_lastScaledId = scaledId;
                    m_lastScaledSourceId = doseId;
                    m_lastScaledFactor = m_appliedFactor;
                }
                m_state.syncSelectedDose();
                m_state.optimizationJustFinished = true;
            }
            m_pending.reset();
            m_pendingScaled.reset();
            m_pendingGrid.reset();
            m_pendingPlan.reset();
        }
    } else if (!m_status.empty()) {
        ImGui::TextColored(m_failed ? getThemeColors().failText : getThemeColors().passText, "%s", m_status.c_str());
    }

    // Not while the worker runs: it owns m_gate and m_calib until it is joined.
    if (!m_running && imported->hasArcs() && m_state.importedPlan) renderCalibration(*imported);
}

//  Effective output calibration block: the diagnostic estimate, the integrity-gate refusal with its
//  reason, the opt-in checkbox and the warning that comes with it. See EffectiveOutputCalibration for
//  what the number means and why it is never written to the machine definition.
void ImportedPlanDoseView::renderCalibration(const ImportedPlan& imported) {
    if (!m_gate && !m_calib) return;  // no RTDOSE at the last computation, or none computed yet

    ImGui::Separator();
    ImGui::TextUnformatted("Effective output calibration (from RTDOSE)");

    if (m_gate && !m_gate->usable) {
        ImGui::TextColored(getThemeColors().failText, "The RTDOSE cannot be used: %s", m_gate->reason.c_str());
        return;
    }

    if (!m_calib) {
        ImGui::TextDisabled("Run \"Compute dose from RTPLAN leaves\" to estimate it from the imported RTDOSE.");
        return;
    }
    if (!m_calib->ok) {
        ImGui::TextColored(getThemeColors().warningText, "No estimate: %s", m_calib->problem.c_str());
        return;
    }

    char line[192];
    snprintf(line, sizeof(line), "Calibration from RTDOSE: %.4f  (n=%zu voxels, MAD=%.4f, IQR=%.4f)",
             m_calib->factor, m_calib->nVoxels, m_calib->mad, m_calib->iqr);
    // A poor fit is still reported - the number and its spread are information - but it is not
    // presented as trustworthy: a structurally mismatched pair (partial or boost RTDOSE grid, wrong
    // plan) yields a median that averages over a distribution with no single scale, and applying it
    // measurably degrades the agreement instead of improving it.
    ImGui::TextColored(m_calib->poorFit ? getThemeColors().warningText : getThemeColors().passText,
                       "%s", line);
    if (ImGui::IsItemHovered()) {
        char tip[768];
        snprintf(tip, sizeof(tip),
                 "%s\n\nVendor dose >= %.0f%% of its max: %zu voxels; %zu survived the gradient exclusion.\n"
                 "Ratio quartiles: p25=%.4f  median=%.4f  p75=%.4f\n"
                 "Source: RTDOSE %s referencing RTPLAN %s\n\n"
                 "Diagnostic only: OptiRad's dose is unchanged unless the checkbox below is on.",
                 EffectiveOutputCalibration::describeSelection({}).c_str(),
                 100.0 * EffectiveOutputCalibration::Options{}.highDoseFraction, m_calib->nHighDose,
                 m_calib->nVoxels, m_calib->p25, m_calib->factor, m_calib->p75,
                 m_state.dicomContext.rtDoseSOPInstanceUID.c_str(),
                 imported.sopInstanceUID.c_str());
        ImGui::SetTooltip("%s", tip);
    }
    if (m_calib->poorFit)
        ImGui::TextColored(getThemeColors().warningText,
                           "Poor fit quality (MAD > 2.5%% or IQR > 5%% of the factor) - inspect before applying.");

    const bool wasChecked = m_applyScaling;
    ImGui::Checkbox("Apply RTDOSE-derived scaling to this session", &m_applyScaling);
    if (ImGui::IsItemHovered())
        ImGui::SetTooltip("Multiply the recomputed dose by the factor above.\n"
                          "Session-scoped: the machine definition is not modified.\n"
                          "Turning it on scales the installed recomputed dose immediately, without\n"
                          "recomputing; turning it off leaves that entry in the dose list - entries\n"
                          "are immutable once installed - and only future computations skip the\n"
                          "scaled copy.%s",
                          m_calib->poorFit ? "\n\nThe current fit quality is poor: applying it may\n"
                                             "make the agreement worse, not better." : "");

    // Toggled on with a result already installed: scale it in place instead of making the user pay
    // for a whole GPU recomputation to get a cube that is arithmetically the installed one times a
    // constant. Toggled off: the installed scaled entry stays (dose entries are immutable).
    if (m_applyScaling && !wasChecked && !installScaledFromInstalledResult(imported))
        m_scaleHint = true;
    else if (!m_applyScaling)
        m_scaleHint = false;

    if (m_scaleHint) {
        ImGui::TextColored(getThemeColors().warningText,
                           "No computed result to scale - run \"Compute dose from RTPLAN leaves\"; the\n"
                           "scaling is then applied to that computation.");
    }

    if (m_applyScaling) {
        ImGui::TextColored(getThemeColors().warningText,
                           "Absolute dose is now calibrated against this RTDOSE - comparisons against it can\n"
                           "validate SHAPE only, not absolute output.");
        if (m_lastApplied)
            ImGui::TextColored(getThemeColors().warningText, "Applied to the installed dose: x%.4f",
                               m_appliedFactor);
    }
}

// Instant scaling: rebuilds the scaled entry from the installed unscaled "(recomputed)" cube - the
// exact m_pendingScaled construction (deep copy, multiply, stats recomputed, progress history
// cleared), just sourced from the dose list instead of a fresh worker run. No GPU work, but not free:
// DoseMatrix is 8 B/voxel (a 256^3 2 mm grid is ~128 MB of copy + scale + getMax/getMean passes) and
// computeStats trilinearly samples every structure voxel, so on large grids this is a visible
// single-action hitch on click - acceptable versus the complexity of a one-shot worker here.
bool ImportedPlanDoseView::installScaledFromInstalledResult(const ImportedPlan& imported) {
    if (!m_calib || !m_calib->ok) return false;  // gate refusal already returned before the checkbox
    const double f = m_calib->factor;

    // The source: the most recent unscaled "(recomputed)" entry of this RTPLAN still in the list.
    const std::string base = "RTPLAN " +
        (imported.label.empty() ? std::string("dose") : imported.label) + " (recomputed)";
    int srcIdx = -1;
    for (int idx = m_state.doseStore.count() - 1; idx >= 0; --idx) {
        const DoseEntry* e = m_state.doseStore.getEntry(idx);
        if (e && e->id == m_lastUnscaledId && e->name == base && e->dose && e->grid) { srcIdx = idx; break; }
    }
    if (srcIdx < 0) return false;  // removed, renamed, or never installed for this patient
    const int srcId = m_state.doseStore.getEntry(srcIdx)->id;
    auto srcDose = m_state.doseStore.getEntry(srcIdx)->dose;
    auto srcGrid = m_state.doseStore.getEntry(srcIdx)->grid;  // copies: addDose may grow the entry vector

    // Duplicate guard: a scaled entry already installed from this very source at this very factor is
    // re-selected, not rebuilt. A different factor (a later run estimated a new one) or a scaled entry
    // the user removed falls through to a fresh install.
    if (m_lastScaledId >= 0 && m_lastScaledSourceId == srcId && m_lastScaledFactor == f) {
        for (int idx = 0; idx < m_state.doseStore.count(); ++idx) {
            const DoseEntry* e = m_state.doseStore.getEntry(idx);
            if (e && e->id == m_lastScaledId) {
                m_state.doseStore.setSelected(idx);
                m_state.syncSelectedDose();
                m_lastApplied = true;
                m_appliedFactor = f;
                return true;
            }
        }
    }

    auto scaled = std::make_shared<ArcPipelineResult>();
    if (const auto it = m_state.arcCache.find(srcId); it != m_state.arcCache.end() && it->second.result)
        scaled = std::make_shared<ArcPipelineResult>(*it->second.result);  // keeps sequence and STF
    else
        Logger::warn("EffectiveOutputCalibration: no cached arc result for the source dose entry " +
                     std::to_string(srcId) + "; the scaled entry is installed without sequence/STF "
                     "(playback and BEV show nothing for it)");  // should be unreachable
    scaled->progressHistory.clear();  // same run's history, not worth duplicating
    scaled->dose = std::make_shared<DoseMatrix>(*srcDose);
    for (size_t i = 0; i < scaled->dose->size(); ++i) scaled->dose->data()[i] *= f;
    if (m_state.patientData)
        scaled->stats = PlanAnalysis::computeStats(*scaled->dose, *m_state.patientData, *srcGrid,
                                                   m_state.importedPlan
                                                       ? m_state.importedPlan->getPrescribedDose()
                                                       : PlanQualityIndices::kDefaultPrescriptionGy);

    char scaledName[160];
    snprintf(scaledName, sizeof(scaledName), "%s scaled x%.4f", base.c_str(), f);
    const int scaledId = m_state.doseStore.addDose(scaledName, scaled->dose, srcGrid);
    m_state.dosePlans[scaledId] = m_state.importedPlan;
    m_state.arcCache[scaledId] = {scaled, -1};
    m_state.invalidateStatsCache(scaledId);
    m_state.syncSelectedDose();
    m_state.optimizationJustFinished = true;

    m_lastApplied = true;
    m_appliedFactor = f;
    m_lastScaledId = scaledId;
    m_lastScaledSourceId = srcId;
    m_lastScaledFactor = f;

    Logger::info("EffectiveOutputCalibration: factor=" + std::to_string(f) + " from " +
                 std::to_string(m_calib->nVoxels) + " voxels (MAD=" + std::to_string(m_calib->mad) +
                 ", IQR=" + std::to_string(m_calib->iqr) +
                 (m_calib->poorFit ? ", poor fit" : "") + "), applied=true (RTDOSE " +
                 m_state.dicomContext.rtDoseSOPInstanceUID + ", RTPLAN " + imported.sopInstanceUID +
                 ") | scaled from installed result | estimator: " +
                 EffectiveOutputCalibration::describeSelection({}));
    return true;
}

void ImportedPlanDoseView::start(const GuiAppState::DaoDoseSettings& dose) {
    if (m_thread.joinable()) m_thread.join();
    m_running = true;
    m_done = false;
    m_failed = false;
    m_state.taskRunning = true;
    m_status.clear();
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        m_stage = "Preparing";
    }

    ArcOptimizationConfig cfg;
    cfg.computeBackend = dose.backend;
    cfg.gpuMemoryBudgetMiB = dose.gpuMemoryBudgetMiB;
    cfg.engineOptions.numThreads = dose.numThreads;
    cfg.engineOptions.excludeExternal = dose.excludeExternal;
    cfg.fluencePixelMm = dose.fluencePixelMm;

    const auto& rtDoseGrid = m_state.patientData->getImportedDoseGridResolution();
    const std::array<double, 3> resolution = m_useRtDoseGrid && rtDoseGrid ? *rtDoseGrid : dose.resolution;
    auto patient = m_state.patientData;
    m_pendingPlan = m_state.importedPlan;
    auto delivery = m_state.importedDelivery;

    // Drop the previous run's calibration before launching: until this worker fills it again, the
    // panel must show nothing rather than the last patient's factor.
    m_calib.reset();
    m_gate.reset();
    m_pendingScaled.reset();
    m_lastApplied = false;
    m_appliedFactor = 1.0;
    m_lastUnscaledId = -1;   // the run installs its own source entry
    m_lastScaledId = -1;
    m_lastScaledSourceId = -1;
    m_lastScaledFactor = 0.0;
    m_scaleHint = false;
    m_calibPatient = m_state.patientData.get();

    // Everything the calibration needs is captured on the GUI thread: the worker must not touch the
    // DoseStore. The imported RTDOSE is the entry PatientPanel installs under this name; if the user
    // renamed it, there is simply no reference dose to estimate against.
    std::shared_ptr<DoseMatrix> vendorDose;
    for (const auto& entry : m_state.doseStore.getEntries())
        if (entry.name == "Imported (DICOM)" && entry.dose) vendorDose = entry.dose;
    if (!vendorDose)
        Logger::info("EffectiveOutputCalibration: no imported RTDOSE entry found for calibration "
                     "(none imported, or the \"Imported (DICOM)\" dose was renamed or removed)");
    const DicomContext context = m_state.dicomContext;
    const ImportedPlan importedCopy = *m_state.patientData->getImportedPlan();
    const bool applyScaling = m_applyScaling;

    m_thread = std::thread([this, cfg, resolution, patient, delivery, vendorDose, context,
                            importedCopy, applyScaling]() {
        try {
            const Plan& plan = *m_pendingPlan;
            m_pendingGrid = std::make_shared<Grid>(Grid::createDoseGrid(patient->getGrid(), resolution));
            auto result = std::make_shared<ArcPipelineResult>(*delivery);
            ArcPipeline::computeDeliveredDose(*result, plan, *patient, *m_pendingGrid, cfg, plan.getPrescribedDose(),
                                              [this](const std::string& stage) {
                                                  std::lock_guard<std::mutex> lock(m_mutex);
                                                  m_stage = stage;
                                              });

            // Effective output calibration against the vendor RTDOSE: gate first, then the median-ratio
            // fit on the unscaled dose. The estimate itself never modifies anything; the factor is
            // applied below only while the checkbox is on, and the log records it either way.
            if (vendorDose) {
                // Two gate arms: the DICOM-attribute integrity check, then the prescription-sanity
                // check on the loaded dose (a partial/boost grid is internally consistent and would
                // pass the estimator's MAD/IQR fit-quality gate while being the wrong reference).
                auto gate = EffectiveOutputCalibration::checkVendorRtDose(context, importedCopy);
                if (gate.usable)
                    gate = EffectiveOutputCalibration::checkPrescriptionSanity(*vendorDose, importedCopy);
                if (!gate.usable) {
                    m_gate = gate;
                } else {
                    const auto est = EffectiveOutputCalibration::estimate(*vendorDose, *result->dose);
                    m_gate = gate;
                    m_calib = est;
                    const std::string src = " (RTDOSE " + context.rtDoseSOPInstanceUID + ", RTPLAN " +
                                            importedCopy.sopInstanceUID + ")";
                    if (!est.ok) {
                        Logger::info("EffectiveOutputCalibration: no estimate from the imported RTDOSE: " +
                                     est.problem + src);
                    } else {
                        Logger::info("EffectiveOutputCalibration: factor=" + std::to_string(est.factor) +
                                     " from " + std::to_string(est.nVoxels) + " voxels (MAD=" +
                                     std::to_string(est.mad) + ", IQR=" + std::to_string(est.iqr) +
                                     (est.poorFit ? ", poor fit" : "") + "), applied=" +
                                     (applyScaling ? "true" : "false") + src + " | estimator: " +
                                     EffectiveOutputCalibration::describeSelection({}));
                        if (applyScaling) {
                            // The unscaled cube is kept as the primary result and the scaled one is a
                            // copy, so both are installed: the user can compare or revert without
                            // recomputing. The history is the same run's, not worth duplicating.
                            const double f = est.factor;
                            auto scaled = std::make_shared<ArcPipelineResult>(*result);
                            scaled->progressHistory.clear();
                            scaled->dose = std::make_shared<DoseMatrix>(*result->dose);
                            for (size_t i = 0; i < scaled->dose->size(); ++i) scaled->dose->data()[i] *= f;
                            scaled->stats = PlanAnalysis::computeStats(*scaled->dose, *patient, *m_pendingGrid,
                                                                       plan.getPrescribedDose());
                            m_pendingScaled = std::move(scaled);
                            m_appliedFactor = f;
                        }
                    }
                }
            }

            const auto& seq = result->sequence;
            char buf[256];
            snprintf(buf, sizeof(buf), "%zu control points | %.0f MU/fraction | %.0f s delivery",
                     seq.controlPoints.size(), seq.totalMU * plan.machineMuPerWeight(), seq.totalTimeSec);
            m_status = buf;
            m_pending = std::move(result);
        } catch (const std::exception& e) {
            Logger::error("Dose from RTPLAN failed: " + std::string(e.what()));
            m_status = "Error: " + std::string(e.what());
            m_failed = true;
            m_pending.reset();
        }
        m_done = true;
#if defined(__gnu_linux__)
        // The dose build frees a lot of short-lived heap (multi-GB with the OpenMP engine); glibc
        // keeps the freed memory in its arenas, so RSS stays pinned long after the run. Hand it
        // back now that the result is stored and the worker's temporaries are gone. Allocator hint
        // only - no effect on results, and skipped on non-glibc platforms.
        malloc_trim(0);
#endif
    });
}

} // namespace optirad
