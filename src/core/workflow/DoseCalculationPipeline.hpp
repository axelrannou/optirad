#pragma once

#include "core/Plan.hpp"
#include "core/Stf.hpp"
#include "core/PatientData.hpp"
#include "dose/FluenceDoseModel.hpp"
#include "dose/IDoseOperator.hpp"
#include "dose/DoseCalcOptions.hpp"
#include "geometry/Grid.hpp"
#include <memory>
#include <functional>
#include <atomic>
#include <array>
#include <string>

namespace optirad {

/// Options for the dose calculation pipeline (matrix-free pencil beam).
struct DoseCalcPipelineOptions {
    std::array<double, 3> resolution = {2.5, 2.5, 2.5};
    int numThreads = 0;                // 0 = all
    bool excludeExternal = true;       // no dose rows for body-only voxels (use direct dose for the full cube)

    double fluencePixelMm = 1.5;       // fluence image pixel; smaller = more accurate and slower
    DoseComputeBackend computeBackend = DoseComputeBackend::Auto;
    size_t gpuMemoryBudgetMiB = 0;
};

/// Result of the dose calculation pipeline.
struct DoseCalcPipelineResult {
    std::shared_ptr<IDoseOperator> doseOp;          // the matrix-free operator
    std::shared_ptr<Grid> doseGrid;
};

/// Progress callback: (currentBeam, totalBeams)
using DoseProgressCallback = std::function<void(int, int)>;

/// Extracts the shared matrix-free dose setup from CLI doseCalc() and GUI PlanningPanel.
/// Handles: grid creation → fluence model build → CUDA operator.
class DoseCalculationPipeline {
public:
    /// Run the full pipeline. Throws on error.
    /// cancelFlag can be nullptr if cancellation is not needed.
    static DoseCalcPipelineResult run(
        const Plan& plan,
        const Stf& stf,
        const PatientData& patientData,
        const DoseCalcPipelineOptions& options,
        DoseProgressCallback progressCallback = nullptr,
        std::atomic<bool>* cancelFlag = nullptr);
};

} // namespace optirad
