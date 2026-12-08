#pragma once

#include "core/ImportedPlan.hpp"
#include "core/ArcSequence.hpp"
#include "core/Aperture.hpp"
#include "core/workflow/PlanBuilder.hpp"
#include <string>
#include <vector>

namespace optirad {

class Plan;
class Machine;

/// Converts a DICOM RTPLAN (`ImportedPlan`) into optirad planning parameters and delivery sequences.
///
/// Leaf positions are used in IEC BEAM LIMITING DEVICE coordinates. Beam geometry applies the imported collimator
/// rotation so the leaf-aligned coordinates are transformed consistently for dose calculation and visualization.
/// Leaf pairs entirely outside the Y jaws are closed and leaf tips are clipped to the X jaws.
class ImportedPlanConverter {
public:
    /// Arcs of the plan's arc beams, in beam order. The control-point spacing is the finest of the arcs (the
    /// MINIMUM of their per-arc means), so a heterogeneous multi-arc plan gets a uniform grid derived from one
    /// arc only and it is an approximation for the others; the optimization spacing is the multiple of it
    /// closest to 10 degrees. Each arc's own spacing is its total gantry travel divided by the number of
    /// slices `toArcSequence` reconstructs from it (the two share one Voronoi tiling, so they cannot
    /// disagree); for a non-uniform arc that is the mean slice width.
    static VmatSettings toVmatSettings(const ImportedPlan& imported);

    /// optirad machine matching the beam mode of the plan's photon beams (6 MV flattened -> TrueBeamSTx_6X,
    /// 6 MV FFF -> TrueBeamSTx_6FFF); empty when the beams disagree or no model matches.
    static std::string suggestMachine(const ImportedPlan& imported);

    /// Fills fractions, delivery mode, arcs or static beam angles, isocenter, prescription and, when one matches
    /// (see `suggestMachine`), the machine. Bixel width and dose-grid resolution are left to the caller.
    static void applyToPlanConfig(const ImportedPlan& imported, PlanConfig& config);

    /// Delivered VMAT sequence of the plan's arc beams, sampled with a Voronoi/boundary-interval
    /// assignment: each control point owns the gantry interval from the midpoint of the previous
    /// gap to the midpoint of the next one (the first and last extending to the arc ends), and
    /// adjacent control points with identical apertures merge into one owner. A slice's MU is the
    /// meterset delivered up to its owner's cumulative weight (in optirad weight units, see
    /// `Plan::machineMuPerWeight`), so both OptiRad's pair-boundary export and Eclipse's
    /// centre-angle (N+2) layout reconstruct with exact apertures. `plan` must have been built
    /// with `toVmatSettings` arcs; its sector width (when it is a VMAT plan with as many arcs)
    /// sets the control points' sector indices.
    static ArcSequenceResult toArcSequence(const ImportedPlan& imported, const Plan& plan);

    /// Why `plan` cannot deliver the imported arcs as they are (empty when it can): not VMAT, different arcs
    /// (angles, direction, couch, collimator), a plan control point spacing that could not have come from
    /// this RTPLAN, isocenter or number of fractions.
    ///
    /// The grid check asks whether the plan's single scalar `controlPointSpacingDeg` could BE this
    /// RTPLAN's spacing, not whether it reproduces every arc's slice count: per arc the spacings that
    /// build its reconstructed count n over its span s form the interval (s / (n + 0.5), s / (n - 0.5)]
    /// (open above when n == 1, since the plan's grid never holds fewer than one control point). A
    /// spacing inside NO arc's interval is reported; a spacing that describes one arc but not another
    /// only says the arcs differ — `toVmatSettings` stores the FINEST arc's mean, so no scalar can
    /// describe them all — and is logged as a warning instead, because `toArcSequence` delivers the
    /// RTPLAN's own slices and the computed dose is unaffected. The ends are open-left/closed-right
    /// because `std::lround` breaks halves away from zero. Arcs whose geometry already differs from
    /// the plan's are skipped by the grid check.
    static std::vector<std::string> arcPlanMismatches(const ImportedPlan& imported, const Plan& plan);

    /// Step-and-shoot segments of the plan's static beams, one result per beam in beam order. Each control-point
    /// pair delivering MU becomes a segment with the aperture of its first control point.
    static std::vector<LeafSequenceResult> toLeafSequences(const ImportedPlan& imported, const Plan& plan);

    /// Differences between the plan and what optirad can reproduce with `machine`.
    static std::vector<std::string> validate(const ImportedPlan& imported, const Machine& machine);

    /// Aperture of a control point with leaf pairs outside the Y jaws closed and tips clipped to the X jaws.
    static Aperture collimatedAperture(const ImportedControlPoint& cp, const std::vector<double>& leafBoundaries);
};

} // namespace optirad
