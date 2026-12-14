#pragma once

#include "core/PatientData.hpp"
#include "core/workflow/PlanAnalysis.hpp"
#include "dose/DoseMatrix.hpp"
#include <functional>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace optirad {

/**
 * Dose comparison metrics that say something a gamma pass rate cannot.
 *
 * A 3%/2 mm gamma rate says two dose distributions are similar; it says nothing about whether the
 * difference would change a decision. These metrics answer the interpretable question instead:
 * for each structure, how much does each DVH endpoint move between two dose grids, and how large
 * a dose error would be needed to move a chosen endpoint by a stated amount.
 *
 * All statistics come from `PlanAnalysis::computeStats`, so the endpoints are exactly the ones the
 * rest of the application reports. `computeStats` parallelises over structures but accumulates each
 * structure sequentially over a sorted dose vector, so the outputs are bit-reproducible.
 */

/// One DVH endpoint delta for one structure.
struct DvhEndpointDelta {
    std::string label;      // "D95", "V40", "mean", "CI", ...
    double reference = 0.0; // value on the reference dose grid
    double evaluated = 0.0; // value on the evaluated dose grid
    double absolute = 0.0;  // evaluated - reference  (Gy for dose endpoints, % for volume endpoints)
    double relative = 0.0;  // absolute / reference * 100, 0 when reference == 0
};

struct StructureDvhDelta {
    std::string name;
    size_t numVoxels = 0;
    std::vector<DvhEndpointDelta> endpoints;  // min, max, mean, D2, D5, D50, D95, D98, V20..V60
    std::vector<DvhEndpointDelta> indices;    // CI and HI (targets only; empty otherwise)

    /// Look up an endpoint by label; nullptr when absent.
    const DvhEndpointDelta* find(const std::string& label) const;
};

struct DvhDeltaReport {
    std::vector<StructureDvhDelta> structures;
    /// Largest |relative| dose-endpoint delta over all structures, in %.
    double maxAbsRelativeDoseDeltaPercent = 0.0;
    /// Largest |absolute| volume-endpoint delta over all structures, in %.
    double maxAbsVolumeDeltaPercent = 0.0;
};

/// Per-structure deltas of every endpoint `StructureDoseStats` produces, evaluated dose against
/// reference dose. Both grids are sampled on the same structure voxels, so a delta of 0 means the
/// two plans are equivalent for that endpoint. `prescribedDose` only affects the CI endpoint.
DvhDeltaReport computeDvhDeltas(const DoseMatrix& reference,
                                const DoseMatrix& evaluated,
                                const PatientData& patient,
                                const Grid& doseGrid,
                                double prescribedDose = 60.0);

/**
 * Dose-error sensitivity of a DVH endpoint (see the note below on what this is and is not).
 *
 * The metric family this replaces is "dose-difference-to-decision" (DDG), which converts a dose
 * error into a change in complication probability through a dose-response model and reports the
 * error large enough to flip a decision. That requires a dose-response function. OptiRad runs on
 * estimated, not commissioned beam data (`data/machines/machine_photons_TrueBeamSTx_6FFF.json`
 * says so in its own description field), and no commissioned response model ships with this
 * repository, so a DDG number produced here could not be presented as a clinical probability
 * without inventing one. What is implemented instead is the honest weaker form: the dose offset
 * that moves a chosen endpoint by a stated amount, with the response model supplied by the caller.
 *
 * A dose-response function maps dose to the probability of the complication, e.g.
 *   TCP(d) = exp(-N * exp(-gamma * d))            (Poisson, with N clonogens and gamma sensitivity)
 *   NTCP(d) = 1/2 * erfc((d - d50) / (gamma50 * d50 * sqrt(2)))  (Lyman-Kutcher-Burman probit)
 * Both are given as helpers below; they are illustrative shapes, not fitted clinical parameters.
 */
using DoseResponseFn = std::function<double(double doseGy)>;

/// Poisson TCP. `numClonogens` and `gammaPerGy` are illustrative, not fitted.
DoseResponseFn poissonTcp(double numClonogens, double gammaPerGy);

/// Lyman-Kutcher-Burman probit NTCP about `d50Gy`. `gamma50Percent` is the fractional slope at d50.
/// Illustrative shape only: no fitted parameter set ships with OptiRad.
DoseResponseFn lkbNtcp(double d50Gy, double gamma50Percent);

struct EndpointSensitivity {
    std::string structure;
    std::string endpoint;         // e.g. "D95"
    double referenceValue = 0.0;  // endpoint on the reference dose [Gy or %]
    double targetDelta = 0.0;     // requested change in the endpoint
    double requiredDoseOffsetGy = 0.0;  // uniform offset achieving it (NaN if unreachable)
    bool monotoneIncreasing = true;     // endpoint direction w.r.t. a positive dose offset

    /// Change in the endpoint produced by a +1 Gy uniform offset (finite difference, Gy^-1 or %-1).
    double slopePerGy = 0.0;
};

/// Sentinel for `decisionThreshold`: no threshold was supplied, so no flip offset is computed.
/// Deliberately not 0.05 or any other plausible-looking number - a default that reads like a
/// commissioned clinical decision level would invite exactly the misreading this API exists to
/// avoid. Callers who want flip offsets must name their own threshold.
inline constexpr double kNoDecisionThreshold = std::numeric_limits<double>::quiet_NaN();

/// One structure's response-flip offset: the uniform dose increase that moves the response of that
/// structure's mean dose past the decision threshold.
struct DecisionFlipOffset {
    std::string structure;
    double meanDoseGy = 0.0;
    double offsetGy = std::numeric_limits<double>::quiet_NaN();  // NaN = threshold unreachable
};

struct DecisionMetricReport {
    std::vector<EndpointSensitivity> sensitivities;
    /// One entry per structure that has dose samples, in `PlanAnalysis::computeStats` order.
    /// EMPTY when no response function was supplied (it is not a parallel array to
    /// `sensitivities`, which is per structure-endpoint pair - read `structure` to pair them).
    std::vector<DecisionFlipOffset> decisionFlipOffsets;
};

/**
 * For each (structure, endpoint) pair, the uniform dose offset that moves the endpoint by
 * `targetDelta`, plus - when a response function is supplied - the offset that moves the response
 * past `decisionThreshold`.
 *
 * `endpoint` names a `StructureDoseStats` field: min, max, mean, D2, D5, D50, D95, D98, V20, V40,
 * V50, V60, CI, HI. Dose endpoints are in Gy, volume endpoints in %.
 *
 * The offset is applied to the whole dose grid, which is what a systematic calibration or
 * heterogeneity error looks like to a DVH; it is not a substitute for a spatially resolved error.
 *
 * Cost: every distinct offset needs one offset grid plus one `PlanAnalysis::computeStats` pass.
 * Evaluations are memoised by offset, so a single pass serves every structure and every requested
 * endpoint rather than one per pair: the worst case is ~34 passes total (the bisection depth plus
 * the two direction probes), not 34 x structures x endpoints. On a 500^3 clinical cube one offset
 * grid is ~1 GB, so the memoisation is what keeps this usable; if you still need less, request
 * fewer endpoints.
 */
DecisionMetricReport computeDoseErrorSensitivity(const DoseMatrix& reference,
                                                 const PatientData& patient,
                                                 const Grid& doseGrid,
                                                 const std::vector<std::string>& endpoints,
                                                 double targetDelta,
                                                 const DoseResponseFn& response = nullptr,
                                                 double decisionThreshold = kNoDecisionThreshold,
                                                 double prescribedDose = 60.0);

/// Reads a `StructureDoseStats` endpoint by label; false when the label is unknown.
bool readEndpoint(const StructureDoseStats& stats, const std::string& label, double& value);

} // namespace optirad
