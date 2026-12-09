#pragma once

#include "core/Aperture.hpp"
#include "core/Beam.hpp"
#include <vector>

namespace optirad {

/// Converts an MLC aperture into per-bixel open fractions for a beam's ray grid.
/// Contract: every `leafTransmission` argument must be finite and in [0, 1)
/// (MachineGeometry::effectiveLeafTransmission(), i.e. 0 unless the machine opted into the model).
/// The methods do not validate it per call (hot loop); MachineLoader rejects bad machine files at load and
/// ArcPipeline re-checks before use.
class ApertureFluence {
public:
    /// Fraction of each ray's bixel (bixel width square, BEV x/z) that is open under `aperture`.
    /// bankA/bankB hold the left/right leaf tips per leaf pair; leafPairBoundariesZ has one more entry
    /// than there are leaf pairs. Result is indexed like the beam's rays.
    /// `leafTransmission` (fraction of primary fluence through closed leaf material, MachineGeometry::effectiveLeafTransmission())
    /// turns the geometric open fraction f into the effective one T + f * (1 - T): a fully closed bixel still
    /// passes T and a fully open one passes 1. T = 0 reproduces the geometric fractions bitwise.
    /// Interleaf leakage and tongue-and-groove shielding are not modelled.
    static std::vector<double> bixelOpenFractions(const Beam& beam,
                                                  const Aperture& aperture,
                                                  const std::vector<double>& leafPairBoundariesZ,
                                                  double leafTransmission = 0.0);

    /// Open fractions of a control point whose leaves keep moving through its angular slice
    /// (integrating continuous motion). Leaf tips follow the piecewise-linear path through the tips of
    /// the previous, current and next control point (positions are those at the slice centres), so the slice
    /// averages the motion from the previous/current midpoint to the current/next midpoint.
    /// `previous`/`next` may be null at the ends of an arc. All apertures must share `leafPairBoundariesZ`.
    /// `leafTransmission` is applied to the time-averaged geometric fraction with the same model as
    /// `bixelOpenFractions`: T + f * (1 - T).
    static std::vector<double> integratedOpenFractions(const Beam& beam,
                                                       const Aperture* previous,
                                                       const Aperture& current,
                                                       const Aperture* next,
                                                       const std::vector<double>& leafPairBoundariesZ,
                                                       double leafTransmission = 0.0);

    /// Adds d(sum_r rayWeight[r] * integratedOpenFractions[r]) / d(tip) to the tip gradients of the three
    /// apertures. `gradPrevious` / `gradNext` may be null (their share goes to the current aperture,
    /// which is what a missing neighbour means). `leafTransmission` must match the value passed to
    /// `integratedOpenFractions`: the derivative of T + f * (1 - T) with respect to a tip is
    /// (1 - T) * d f / d tip, so every geometric tip gradient is scaled by (1 - T).
    static void accumulateIntegratedTipGradient(const Beam& beam,
                                                const Aperture* previous,
                                                const Aperture& current,
                                                const Aperture* next,
                                                const std::vector<double>& leafPairBoundariesZ,
                                                const std::vector<double>& rayWeight,
                                                Aperture* gradPrevious,
                                                Aperture& gradCurrent,
                                                Aperture* gradNext,
                                                double leafTransmission = 0.0);
};

} // namespace optirad
