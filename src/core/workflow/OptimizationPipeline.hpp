#pragma once

#include "optimization/ObjectiveBuilder.hpp"
#include "optimization/ObjectiveProtocol.hpp"
#include "optimization/IOptimizer.hpp"
#include "core/workflow/FinalDose.hpp"
#include "dose/DoseInfluenceMatrix.hpp"
#include "dose/DoseMatrix.hpp"
#include "core/workflow/PlanAnalysis.hpp"
#include "core/PatientData.hpp"
#include "core/Plan.hpp"
#include "core/Stf.hpp"
#include "geometry/Grid.hpp"
#include <memory>
#include <vector>
#include <string>
#include <atomic>
#include <functional>

namespace optirad {

/// Configuration for the optimization pipeline.
struct OptimizationConfig {
    int maxIterations = 400;
    double tolerance = 1e-5;
    double targetDose = 0.0;   // prescription (Gy); required (> 0), there is no default

    // Eclipse-style normal tissue objective (dose fall-off outside the targets)
    NtoSettings nto;

    // Spatial smoothing (quadratic difference penalty)
    double spatialSmoothingWeight = 0.0;  // lambda

    // Regularization
    double l2RegWeight = 0.0;   // alpha (Tikhonov: sum w_i^2)
    double l1RegWeight = 0.0;   // beta  (Total MU: sum w_i)

    /// Fluence pixel size, backend and GPU budget for the final dose gather; set from the
    /// workflow options (the same the plan was computed with), not from the operator.
    FinalDoseOptions finalDose;
};

/// Result of the optimization pipeline.
struct OptimizationPipelineResult {
    std::vector<double> weights;
    std::shared_ptr<DoseMatrix> doseResult;
    std::vector<StructureDoseStats> stats;
    int iterations = 0;
    double finalObjective = 0.0;
    bool converged = false;
};

/// Extracts the shared optimization workflow from CLI optimize() and GUI OptimizationPanel.
/// Handles: objective building → optimizer → forward dose → plan analysis.
class OptimizationPipeline {
public:
    /// Run optimization using a protocol (auto-detects PTV targets).
    static OptimizationPipelineResult run(
        const IDoseOperator& dij,
        const OptimizationConfig& config,
        const ObjectiveProtocol& protocol,
        const PatientData& patientData,
        const Grid& doseGrid,
        const Stf* stf = nullptr,
        const Plan* plan = nullptr);

    /// Run optimization using pre-built objectives.
    static OptimizationPipelineResult runWithObjectives(
        const IDoseOperator& dij,
        const OptimizationConfig& config,
        BuiltObjectives objectives,
        const PatientData& patientData,
        const Grid& doseGrid,
        IterationCallback iterCallback = nullptr,
        const Stf* stf = nullptr,
        const Plan* plan = nullptr);
};

} // namespace optirad
