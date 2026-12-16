#include "LeafSequencingPipeline.hpp"
#include "sequencing/LeafSequencer.hpp"
#include "sequencing/DeliverableDoseCalculator.hpp"
#include "utils/Logger.hpp"
#include <chrono>
#include <numeric>

namespace optirad {

LeafSequencingPipelineResult LeafSequencingPipeline::run(
    const std::vector<double>& weights,
    const Stf& stf,
    const IDoseOperator& doseOp,
    const Plan& plan,
    const PatientData& patientData,
    const Grid& doseGrid,
    const LeafSequencerOptions& opts,
    ProgressCallback progressCb,
    const FinalDoseOptions& finalDose) {

    LeafSequencingPipelineResult result;
    auto startTime = std::chrono::steady_clock::now();

    const auto& mlc = plan.getMachine().getGeometry();
    size_t numBeams = stf.getCount();

    Logger::info("LeafSequencingPipeline: " + std::to_string(numBeams) +
                 " beams, " + std::to_string(opts.numLevels) + " intensity levels");

    // Compute global bixel offsets
    std::vector<size_t> beamBixelOffset(numBeams + 1, 0);
    for (size_t bi = 0; bi < numBeams; ++bi) {
        beamBixelOffset[bi + 1] = beamBixelOffset[bi] +
                                   stf.getBeam(bi)->getTotalNumOfBixels();
    }

    // Sequence each beam
    result.beamSequences.resize(numBeams);

#ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic)
#endif
    for (size_t bi = 0; bi < numBeams; ++bi) {
        const auto* beam = stf.getBeam(bi);
        auto fluence = FluenceMap::fromBeamWeights(*beam, weights, beamBixelOffset[bi]);
        result.beamSequences[bi] = LeafSequencer::sequenceBeam(fluence, mlc, opts);
        result.beamSequences[bi].beamIndex = bi;

        if (progressCb) {
            progressCb(static_cast<int>(bi + 1), static_cast<int>(numBeams));
        }
    }

    // Aggregate statistics
    result.totalSegments = 0;
    result.totalMU = 0.0;
    double fidelitySum = 0.0;
    int fidelityCount = 0;
    for (const auto& seq : result.beamSequences) {
        result.totalSegments += static_cast<int>(seq.segments.size());
        result.totalMU += seq.totalMU;
        if (!seq.segments.empty()) {
            fidelitySum += seq.fluenceFidelity;
            ++fidelityCount;
        }
    }
    result.meanFidelity = (fidelityCount > 0) ? fidelitySum / fidelityCount : 0.0;

    Logger::info("LeafSequencingPipeline: " + std::to_string(result.totalSegments) +
                 " segments, " + std::to_string(result.totalMU) + " MU, fidelity=" +
                 std::to_string(result.meanFidelity));

    // Compute deliverable dose. The machine's leaf transmission adds the leakage floor of the fluence
    // blocked by the leaves (validated in the calculator); the incident fluence comes from the sequenced
    // segment MU, so no extra input is needed here.
    const double leafTransmission = mlc.effectiveLeafTransmission();
    auto delResult = DeliverableDoseCalculator::compute(
        result.beamSequences, stf, doseOp, mlc, doseGrid, leafTransmission,
        plan.getMachine().getData().outputCGyPerMU);
    result.deliverableWeights = std::move(delResult.deliverableWeights);
    result.deliverableDose = std::move(delResult.dose);

    if (!doseOp.hasAllRows()) {
        // The model skips external-only voxels; the final deliverable dose comes from a
        // domain-covered model over the external body, gathered on the device instead of a
        // direct ray re-trace.
        result.deliverableDose = computeDomainCoveredFinalDose(
            plan, stf, patientData, doseGrid, result.deliverableWeights,
            doseOp.engineOptions(), finalDose);
    }

    // Compute plan statistics for the deliverable dose
    double prescribedDose = plan.getPrescribedDose();
    // Shared constant, not a local guess: the CLI and the GUI recompute the course aggregate from
    // these same stats, and a per-structure 66 Gy / aggregate 60 Gy split silently reports two
    // different prescriptions for one plan whenever the plan carries none.
    if (prescribedDose <= 0.0) prescribedDose = PlanQualityIndices::kDefaultPrescriptionGy;

    if (result.deliverableDose) {
        result.deliverableStats = PlanAnalysis::computeStats(
            *result.deliverableDose, patientData, doseGrid, prescribedDose);

        Logger::info("LeafSequencingPipeline: deliverable dose max=" +
                     std::to_string(result.deliverableDose->getMax()) + " Gy");
    }

    auto endTime = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(endTime - startTime).count();
    Logger::info("LeafSequencingPipeline: completed in " + std::to_string(elapsed) + "s");

    return result;
}

} // namespace optirad
