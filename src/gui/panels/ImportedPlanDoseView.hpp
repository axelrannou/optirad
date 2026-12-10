#pragma once

#include "../AppState.hpp"
#include "core/workflow/ArcPipeline.hpp"
#include "core/workflow/PlanBuilder.hpp"
#include "validation/EffectiveOutputCalibration.hpp"
#include <atomic>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>

namespace optirad {

/// Imported RTPLAN of the Planning panel: the plan built from it (installed at import, linked to the imported
/// RTDOSE) and the delivered dose of its own leaves and MU (no optimization), stored as a new dose linked to
/// that plan, so the Leaf Sequencing panel, the delivery playback and the BEV, 3D and slice views show it.
class ImportedPlanDoseView {
public:
    explicit ImportedPlanDoseView(GuiAppState& state);
    ~ImportedPlanDoseView();

    bool running() const { return m_running.load(); }

    /// Builds the plan of the patient's imported RTPLAN (default pencil-beam machine, RTDOSE grid) with its
    /// leaves and MU and makes it the current plan; `importedDoseId` (the imported RTDOSE, or -1) is linked to
    /// it. Does nothing without an imported RTPLAN; errors are logged and leave no plan.
    static void installImported(GuiAppState& state, int importedDoseId);

    struct PreparedPlan {
        PlanBuilder::Result built;
        std::shared_ptr<ArcPipelineResult> delivery;
        std::vector<LeafSequenceResult> segments;
    };
    /// Prepare without mutating GUI state; may run on a worker and throws on build errors.
    static PreparedPlan prepareImported(std::shared_ptr<PatientData> patient, const ImportedPlan& imported);
    static void installPrepared(GuiAppState& state, int importedDoseId, PreparedPlan prepared);

    /// Summary and "Compute dose from RTPLAN leaves". `dose` holds the dose grid and engine settings.
    void render(const GuiAppState::DaoDoseSettings& dose);

private:
    void start(const GuiAppState::DaoDoseSettings& dose);
    void renderCalibration(const ImportedPlan& imported);

    /// Builds the scaled dose immediately from the installed unscaled recomputed result (deep copy of
    /// its cube, multiplied by the estimated factor, stats recomputed) and installs it as selected,
    /// instead of forcing a full recomputation. No-op with no valid estimate or no installed source;
    /// sets m_scaleHint then. Re-toggling with the same source and factor re-selects the existing
    /// entry rather than installing a duplicate. Runs on the GUI thread: no GPU work, but the copy +
    /// scale + stats over a large grid (8 B/voxel cube, per-structure-voxel sampling) is a visible
    /// single-action hitch on click - acceptable versus the complexity of a one-shot worker.
    bool installScaledFromInstalledResult(const ImportedPlan& imported);

    GuiAppState& m_state;
    bool m_useRtDoseGrid = true;

    std::atomic<bool> m_running{false};
    std::atomic<bool> m_done{false};
    std::thread m_thread;
    std::mutex m_mutex;              // guards m_stage
    std::string m_stage;
    std::string m_status;
    bool m_failed = false;

    // Worker results, installed on the GUI thread
    std::shared_ptr<Plan> m_pendingPlan;
    std::shared_ptr<ArcPipelineResult> m_pending;
    std::shared_ptr<ArcPipelineResult> m_pendingScaled;  // scaled copy, installed alongside m_pending
    std::shared_ptr<Grid> m_pendingGrid;
    double m_appliedFactor = 1.0;                    // the factor m_pendingScaled refers to
    bool m_lastApplied = false;                      // the installed dose carries the factor

    // Effective output calibration from the loaded vendor RTDOSE. The estimate runs automatically in
    // the compute worker (diagnostic only); the factor is applied to the recomputed dose while
    // m_applyScaling is set, for that computation only. Session-scoped: never written to a machine file.
    // All of it is patient-scoped: start() resets it before each run and render() resets it when the
    // patient changes, so a stale factor can never be shown next to another patient's RTDOSE.
    bool m_applyScaling = false;
    const void* m_calibPatient = nullptr;            // patient the calibration state below belongs to
    std::optional<EffectiveOutputCalibration::Estimate> m_calib;
    std::optional<EffectiveOutputCalibration::Integrity> m_gate;

    // Instant scaling: the dose entries the last computation installed, so toggling the checkbox on
    // after the fact can scale the installed cube instead of recomputing. -1: nothing installed (yet).
    int m_lastUnscaledId = -1;                       // unscaled "(recomputed)" entry of the last run
    int m_lastScaledId = -1;                         // scaled entry installed for that source
    int m_lastScaledSourceId = -1;                   // unscaled entry the scaled one was built from
    double m_lastScaledFactor = 0.0;                 // factor the scaled entry carries
    bool m_scaleHint = false;                        // checkbox on but there is nothing to scale
};

} // namespace optirad
