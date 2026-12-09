#pragma once

#include "core/Aperture.hpp"
#include "core/FluenceMap.hpp"
#include "core/Stf.hpp"
#include "core/Machine.hpp"
#include "dose/IDoseOperator.hpp"
#include "dose/DoseMatrix.hpp"
#include "geometry/Grid.hpp"
#include <vector>
#include <memory>

namespace optirad {

/// Result of deliverable dose computation.
struct DeliverableDoseResult {
    /// Effective bixel weights after leaf sequencing.
    std::vector<double> deliverableWeights;

    /// Dose matrix computed from deliverable weights.
    std::shared_ptr<DoseMatrix> dose;
};

/// Converts leaf sequence apertures back into effective bixel weights
/// and computes the resulting deliverable dose via the matrix-free dose operator.
/// Like the VMAT path (ApertureFluence), this models primary MLC leaf transmission
/// (MachineGeometry::effectiveLeafTransmission()); see `compute` for the model. Interleaf leakage and
/// tongue-and-groove shielding are not modelled in either path.
class DeliverableDoseCalculator {
public:
    /// Compute deliverable dose from leaf sequences.
    /// For each beam, determines which bixels are open in each segment,
    /// builds effective weights, and computes dose = A x weights.
    ///
    /// `leafTransmission` (T = `mlc.effectiveLeafTransmission()`, fraction of the primary fluence passing closed
    /// leaf material) models MLC transmission. This path reconstructs the open weight from the quantized
    /// fluence (matRad), so no per-bixel open fraction is available; summing the VMAT model over the
    /// beam's segments instead — f is 0 or 1 per segment, mu_j the segment MU — gives
    ///     w_eff = T * MU_beam + (1 - T) * w_del,   MU_beam = sum_j mu_j of that beam
    /// which is exactly `ApertureFluence`'s `T + f (1 - T)` times the incident fluence, with the incident
    /// fluence being the beam's total MU at *every* bixel (the beam sweeps the whole grid and the leaves
    /// block it). `MU_beam` is summed from the segments, not taken from `LeafSequenceResult::totalMU`, so
    /// a stale total cannot invent a leakage floor; a beam with quantized fluence but no segment MU is
    /// left unattenuated (with a warning) rather than scaled down.
    /// Endpoints are exact and match the VMAT path: T = 0 reproduces the previous weights bitwise; a
    /// bixel open in every segment (w_del = MU_beam) stays MU_beam; a fully shielded one (w_del = 0)
    /// becomes the leakage floor T * MU_beam. For sequencer output w_del <= MU_beam holds by
    /// construction, so transmission only ever raises the deliverable dose. A hand-built input that
    /// violates it (w_del > MU_beam) would make the model *lower* that bixel: the calculator then keeps
    /// max(model, w_del) and warns once per beam instead of silently reducing a deliverable dose.
    ///
    /// `leafTransmission` must be finite and in [0, 1) (validated here; MachineLoader already rejects bad
    /// machine files). It is an explicit argument rather than read from `mlc` — same convention as the
    /// VMAT path — so the caller states what it validated; pass `mlc.effectiveLeafTransmission()`, which is
    /// `mlc.leafTransmission` only when the machine sets `MLC.apply_leaf_transmission` (opt-in).
    /// Nothing differentiates this dose (step-and-shoot sequencing is not part of a gradient), so no
    /// (1 - T) gradient term is needed; if a gradient consumer is ever added, it must scale the w_del
    /// term by (1 - T) and the T * MU_beam term by d(T * MU_beam)/d(input).
    /// `outputCGyPerMU` is the machine's absolute output calibration (MachineData::outputCGyPerMU, default
    /// 1.0). It is reported in the provenance log only: the dose itself is materialized by `doseOp`, which
    /// already applies the factor inside the engine, so the calculator must not apply it a second time.
    /// It is an explicit argument — same convention as `leafTransmission` — so the caller states what it
    /// validated and the log records the factor that was in force for the run.
    static DeliverableDoseResult compute(
        const std::vector<LeafSequenceResult>& beamSequences,
        const Stf& stf,
        const IDoseOperator& doseOp,
        const MachineGeometry& mlc,
        const Grid& doseGrid,
        double leafTransmission = 0.0,
        double outputCGyPerMU = 1.0);
};

} // namespace optirad
