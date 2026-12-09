#include "DeliverableDoseCalculator.hpp"
#include "core/FluenceMap.hpp"
#include "utils/Logger.hpp"

#include <cmath>
#include <algorithm>
#include <stdexcept>

namespace optirad {

DeliverableDoseResult DeliverableDoseCalculator::compute(
    const std::vector<LeafSequenceResult>& beamSequences,
    const Stf& stf,
    const IDoseOperator& doseOp,
    const MachineGeometry& mlc,
    const Grid& doseGrid,
    double leafTransmission,
    double outputCGyPerMU) {

    // NaN comparisons are all false: without the finite check a NaN would silently propagate into the
    // weights. MachineLoader gates machine files at load; this is the second line (same as ArcPipeline).
    if (!std::isfinite(leafTransmission) || leafTransmission < 0.0 || leafTransmission >= 1.0)
        throw std::invalid_argument("DeliverableDoseCalculator: leaf transmission must be finite and in [0, 1), got " +
                                    std::to_string(leafTransmission));
    // Logged unconditionally, as the VMAT path does. All three values go in the line because a run log is
    // often the only surviving per-plan record (machine files get edited afterwards): "T = 0" alone cannot
    // distinguish a machine with no leakage from one whose 1.8 % the user chose not to model. The absolute
    // output calibration goes in the same line for the same reason — it scales every Gy the run produces,
    // and it is reported, not applied: `doseOp` already applies it inside the engine, so applying it here
    // too would double-count it.
    Logger::info("DeliverableDoseCalculator: SMLC deliverable dose uses leaf transmission T=" +
                 std::to_string(leafTransmission) + " (machine leaf_transmission=" +
                 std::to_string(mlc.leafTransmission) +
                 ", apply_leaf_transmission=" + (mlc.applyLeafTransmission ? "true" : "false") +
                 ", output_cGy_per_MU=" + std::to_string(outputCGyPerMU) + ")");

    DeliverableDoseResult result;
    size_t totalBixels = doseOp.getNumBixels();
    result.deliverableWeights.assign(totalBixels, 0.0);

    // Compute global bixel offsets per beam (same indexing as PencilBeamEngine)
    size_t numBeams = stf.getCount();
    std::vector<size_t> beamBixelOffset(numBeams + 1, 0);
    for (size_t bi = 0; bi < numBeams; ++bi) {
        const auto* beam = stf.getBeam(bi);
        beamBixelOffset[bi + 1] = beamBixelOffset[bi] + beam->getTotalNumOfBixels();
    }

    // Reconstruct deliverable weights from quantized fluence maps
    // (matRad approach: w = D_0(bixelIndex) / numLevels * calFac)
    for (size_t bi = 0; bi < numBeams && bi < beamSequences.size(); ++bi) {
        const auto& seqResult = beamSequences[bi];
        const auto* beam = stf.getBeam(bi);
        if (!beam || seqResult.quantizedFluence.empty()) continue;

        size_t offset = beamBixelOffset[bi];
        double bw = beam->getBixelWidth();
        double calFac = seqResult.calFac;
        int numLevels = seqResult.numLevels;
        if (numLevels <= 0 || calFac <= 0.0) continue;

        // Fluence incident on the MLC at every bixel of this beam: the sum of the delivered segment
        // weights. Derived from the segments themselves (the same data the quantized fluence was
        // filtered through) rather than LeafSequenceResult::totalMU, so an unset or stale total cannot
        // invent a leakage floor.
        double beamTotalMU = 0.0;
        for (const auto& seg : seqResult.segments) beamTotalMU += seg.weight;
        // Quantized fluence without segments (a hand-built or partially filled result): the incident
        // fluence is unknown, and applying the model with MU = 0 would *reduce* the weights. Skip the
        // transmission for that beam rather than invent a floor or silently lower the dose.
        const bool applyTransmission = leafTransmission > 0.0 && beamTotalMU > 0.0;
        if (!applyTransmission && leafTransmission > 0.0 && beamTotalMU <= 0.0 &&
            std::any_of(seqResult.quantizedFluence.begin(), seqResult.quantizedFluence.end(),
                        [](int level) { return level != 0; })) {
            Logger::warn("DeliverableDoseCalculator: beam " + std::to_string(bi) +
                         " has quantized fluence but no segment MU; leaf transmission not applied to it");
        }

        // Set when a bixel's reconstructed weight exceeds the beam's total MU, which the model cannot
        // handle without lowering that bixel (see the guard in the ray loop). Warn once per beam.
        bool overshootWarned = false;

        // Reconstruct the fluence map grid parameters from ray positions
        double xMin = 1e30, zMin = 1e30;
        double xMax = -1e30, zMax = -1e30;
        for (size_t ri = 0; ri < beam->getNumOfRays(); ++ri) {
            const auto& pos = beam->getRay(ri)->getRayPosBev();
            xMin = std::min(xMin, pos[0]);
            xMax = std::max(xMax, pos[0]);
            zMin = std::min(zMin, pos[2]);
            zMax = std::max(zMax, pos[2]);
        }
        int nCols = static_cast<int>(std::round((xMax - xMin) / bw)) + 1;
        int nRows = static_cast<int>(std::round((zMax - zMin) / bw)) + 1;

        // For each ray, look up its quantized fluence and convert to weight
        for (size_t ri = 0; ri < beam->getNumOfRays(); ++ri) {
            const auto& pos = beam->getRay(ri)->getRayPosBev();
            int col = static_cast<int>(std::round((pos[0] - xMin) / bw));
            int row = static_cast<int>(std::round((pos[2] - zMin) / bw));

            if (row < 0 || row >= nRows || col < 0 || col >= nCols) continue;

            size_t fmIdx = static_cast<size_t>(row) * nCols + col;
            if (fmIdx >= seqResult.quantizedFluence.size()) continue;

            int D0 = seqResult.quantizedFluence[fmIdx];
            double deliverableWeight = static_cast<double>(D0) / numLevels * calFac;

            size_t globalIdx = offset + ri;
            if (globalIdx >= totalBixels) continue;

            // Primary transmission. Summing the VMAT model T + f (1 - T) over the segments of this beam
            // (f is 0 or 1 per segment, mu_j the segment MU) gives
            //     w_eff = T * sum_j mu_j + (1 - T) * sum_j f_j * mu_j = T * MU_beam + (1 - T) * w_del
            // The fluence incident on the MLC is the beam's total MU at *every* bixel — the beam passes
            // over the whole grid and the leaves block it — so a fully shielded bixel (w_del = 0) still
            // receives T * MU_beam, the leakage floor this model exists to add. MU_beam is the sum of the
            // segment weights. Written to leave the T = 0 case bitwise identical.
            //
            // For sequencer output w_del <= MU_beam holds by construction (w_del sums the level weights of
            // the segments open at that bixel), so the model only ever raises the weight. A hand-built or
            // truncated input can break that (e.g. D0 = numLevels with a short segment list), where the
            // model would *lower* the bixel; keep the larger of the two and warn once per beam rather than
            // silently reduce a deliverable dose.
            if (applyTransmission) {
                const double transmitted = leafTransmission * beamTotalMU +
                                           (1.0 - leafTransmission) * deliverableWeight;
                if (transmitted < deliverableWeight) {
                    if (!overshootWarned) {
                        Logger::warn("DeliverableDoseCalculator: beam " + std::to_string(bi) +
                                     " has a bixel weight above its total segment MU (" +
                                     std::to_string(deliverableWeight) + " > " + std::to_string(beamTotalMU) +
                                     "); leaf transmission would lower it, keeping the larger weight");
                        overshootWarned = true;
                    }
                } else {
                    deliverableWeight = transmitted;
                }
            }
            result.deliverableWeights[globalIdx] = deliverableWeight;
        }
    }

    // Forward dose of the deliverable weights through the matrix-free operator
    auto doseData = doseOp.computeDose(result.deliverableWeights);
    auto doseMat = std::make_shared<DoseMatrix>();
    doseMat->setGrid(doseGrid);
    doseMat->allocate();
    std::copy(doseData.begin(), doseData.end(), doseMat->data());
    result.dose = std::move(doseMat);

    return result;
}

} // namespace optirad
