#pragma once

#include "core/PatientData.hpp"
#include "core/Plan.hpp"
#include "core/Stf.hpp"
#include "dose/DoseCalcOptions.hpp"
#include "dose/DoseInfluenceMatrix.hpp"
#include "dose/DoseMatrix.hpp"
#include "dose/FluenceDoseModel.hpp"
#include "geometry/Grid.hpp"
#include <memory>
#include <vector>

namespace optirad {

/// Settings for the final (deliverable) dose of a workflow: the fluence discretisation and the
/// backend the plan was computed with. Callers thread these from their own options/state; they
/// must not be reconstructed from an operator's engineOptions(), which is empty for a stored Dij
/// and would silently select the wrong backend or pixel size.
struct FinalDoseOptions {
    double pixelMm = 1.5;            // fluence pixel size, same as the model the plan was optimized with
    DoseComputeBackend backend = DoseComputeBackend::Auto;
    size_t gpuMemoryBudgetMiB = 0;   // 0 = automatic (fraction of free device memory)
};

/// Final dose of a plan as a single device-side gather over a domain-covered matrix-free fluence
/// model: the model records cover every voxel of the external body (exactly the domain
/// calculateDoseDirect() deposits into), so its computeDose() is complete without a full ray
/// re-trace of the dose cube. baseEngineOptions carries the engine settings (the depth tracing is
/// the same engine math; thresholds are irrelevant here). The residual against a direct
/// calculation is the fluence pixel discretisation; see docs/dose.md.
std::shared_ptr<DoseMatrix> computeDomainCoveredFinalDose(
    const Plan& plan,
    const Stf& stf,
    const PatientData& patientData,
    const Grid& doseGrid,
    const std::vector<double>& weights,
    const DoseCalcOptions& baseEngineOptions,
    const FinalDoseOptions& options);

} // namespace optirad
