#include "FinalDose.hpp"

#include "dose/FluenceDoseOperator.hpp"
#include "dose/engines/PencilBeamEngine.hpp"

#include <algorithm>

namespace optirad {

std::shared_ptr<DoseMatrix> computeDomainCoveredFinalDose(
    const Plan& plan,
    const Stf& stf,
    const PatientData& patientData,
    const Grid& doseGrid,
    const std::vector<double>& weights,
    const DoseCalcOptions& baseEngineOptions,
    const FinalDoseOptions& options)
{
    PencilBeamEngine engine;
    engine.setOptions(baseEngineOptions);
    FluenceModelOptions fmo;
    fmo.pixelMm = options.pixelMm;
    // The final-dose model is matrix-free and CUDA-required by policy. DoseComputeBackend::CPU
    // survives only as the test-only reference-model opt-in (see FluenceModelOptions), which must
    // never reach a production final dose; map it to Auto here (single choke point).
    fmo.backend = options.backend == DoseComputeBackend::CPU ? DoseComputeBackend::Auto : options.backend;
    fmo.gpuMemoryBudgetMiB = options.gpuMemoryBudgetMiB;
    fmo.coverFullDomain = true;
    fmo.forwardOnly = options.forwardOnly;
    const FluenceDoseOperator finalOp(
        std::make_shared<FluenceDoseModel>(
            engine.buildFluenceModel(plan, stf, patientData, doseGrid, fmo)),
        std::make_shared<Stf>(stf));
    const auto dose = finalOp.computeDose(weights);
    auto result = std::make_shared<DoseMatrix>();
    result->setGrid(doseGrid);
    result->allocate();
    std::copy(dose.begin(), dose.end(), result->data());
    return result;
}

} // namespace optirad
