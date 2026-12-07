#include "DoseCalculationPipeline.hpp"
#include "dose/FluenceDoseOperator.hpp"
#include "dose/engines/PencilBeamEngine.hpp"
#include "utils/Logger.hpp"

namespace optirad {

DoseCalcPipelineResult DoseCalculationPipeline::run(
    const Plan& plan,
    const Stf& stf,
    const PatientData& patientData,
    const DoseCalcPipelineOptions& options,
    DoseProgressCallback progressCallback,
    std::atomic<bool>* cancelFlag) {

    DoseCalcPipelineResult result;

    // Create dose grid
    const auto& ctGrid = patientData.getGrid();
    result.doseGrid = std::make_shared<Grid>(
        Grid::createDoseGrid(ctGrid, options.resolution));

    auto dims = result.doseGrid->getDimensions();
    Logger::info("Dose grid: " + std::to_string(dims[0]) + "x" +
                 std::to_string(dims[1]) + "x" + std::to_string(dims[2]));

    PencilBeamEngine engine;
    if (cancelFlag) engine.setCancelFlag(cancelFlag);
    if (progressCallback) {
        engine.setProgressCallback(
            [&progressCallback](int current, int total, const std::string&) { progressCallback(current, total); });
    }
    DoseCalcOptions opts;
    opts.numThreads = options.numThreads;
    opts.excludeExternal = options.excludeExternal;
    engine.setOptions(opts);

    FluenceModelOptions mo;
    mo.pixelMm = options.fluencePixelMm;
    mo.backend = options.computeBackend;
    mo.gpuMemoryBudgetMiB = options.gpuMemoryBudgetMiB;
    auto model = std::make_shared<FluenceDoseModel>(
        engine.buildFluenceModel(plan, stf, patientData, *result.doseGrid, mo));
    result.doseOp = std::make_shared<FluenceDoseOperator>(model, std::make_shared<Stf>(stf));
    return result;
}

} // namespace optirad
