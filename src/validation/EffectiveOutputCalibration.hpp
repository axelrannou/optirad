#pragma once

#include "core/ImportedPlan.hpp"
#include "dose/DoseMatrix.hpp"
#include "io/DicomContext.hpp"

#include <cstddef>
#include <string>

namespace optirad {

/**
 * Estimate of the machine's effective absolute output calibration from a vendor RTDOSE.
 *
 * MachineData::output_cGy_per_MU (docs/dose.md#absolute-mu-calibration) is a commissioning
 * measurement of the machine. When only a delivered plan and its vendor dose are available, the
 * ratio between the two dose cubes answers a weaker but useful question: what output factor would
 * have made OptiRad reproduce this vendor dose? That is the effective output calibration, and it
 * is a property of the plan/vendor-dose pair, not of the machine - which is why it is never
 * written to a machine file and never applied by the engine.
 *
 * The estimate is a robust spatial fit, not an iso-point or max-dose ratio: OptiRad's dose is
 * trilinearly interpolated onto the vendor grid in patient space (the same Grid mapping
 * GammaAnalysis uses), a high-dose, low-gradient voxel selection is made on the vendor dose, and
 * the factor is the MEDIAN of the vendor/OptiRad ratios over that selection. A median is immune to
 * the handful of voxels where the two engines legitimately disagree (penumbra, interpolation at
 * steep gradients, small hot spots), which a mean or a single-point ratio is not.
 *
 * Nothing here modifies a dose: applying the factor is the caller's decision.
 */
class EffectiveOutputCalibration {
public:
    struct Options {
        /// Voxels are used when the vendor dose is at least this fraction of the vendor maximum.
        /// 0.5 keeps the fit in the high-dose plateau, where the dose is well determined and the
        /// difference between two engines is dominated by output, not by penumbra or scatter.
        double highDoseFraction = 0.5;

        /// A voxel is dropped when any in-bounds face neighbour of the vendor dose differs from it
        /// by more than this fraction of the vendor maximum. Inside the >= 50 % region, a 5 % step
        /// between adjacent voxels is a genuinely steep local gradient, and there a sub-voxel grid
        /// mismatch or a trilinear interpolation error turns into a large dose ratio error that
        /// would bias the fit. Steep-gradient exclusion is standard in dose-transfer and
        /// dose-reconstruction studies for the same reason.
        double gradientToleranceFraction = 0.05;

        /// Individual ratios outside this range are dropped: they are a unit error or an empty
        /// OptiRad voxel, not a calibration. The bounds match the loader gate on
        /// output_cGy_per_MU (docs/io.md), so the estimator can never propose a factor the machine
        /// file itself would reject.
        double minRatio = 0.5;
        double maxRatio = 2.0;

        /// Below this many surviving voxels the fit is refused: a calibration from a handful of
        /// voxels is noise presented as a number.
        size_t minVoxels = 16;

        /// Fit-quality gate. A well-determined output calibration is a *constant* ratio, so the
        /// spread of the surviving ratios is small: on a matched plan/vendor pair the MAD is at the
        /// 0.5 % level. When the two dose cubes are structurally different (a partial or boost
        /// RTDOSE grid, a different plan, a wrong machine model), the median still returns a number
        /// - but it averages over a distribution that has no single scale, and applying it makes the
        /// agreement worse rather than better. These thresholds flag that case: the estimate is
        /// reported, marked poor, and must not be presented as trustworthy.
        double maxMadFraction = 0.025;  ///< poor when MAD > 2.5 % of the factor
        double maxIqrFraction = 0.05;   ///< poor when IQR > 5 % of the factor
    };

    struct Estimate {
        bool ok = false;
        std::string problem;   ///< Why there is no estimate; empty when ok.

        double factor = 1.0;   ///< Median of the vendor/OptiRad ratios (the effective calibration).
        size_t nVoxels = 0;    ///< Voxels the median was taken over.
        size_t nHighDose = 0;  ///< Voxels above the high-dose cut before the gradient exclusion.

        double mad = 0.0;      ///< Median absolute deviation of the ratios (fit quality).
        double iqr = 0.0;      ///< Interquartile range of the ratios.
        double p25 = 0.0;
        double p75 = 0.0;
        bool poorFit = false;  ///< MAD or IQR above the Options thresholds: a number, not a calibration.
    };

    /// Verdict on whether a vendor RTDOSE may be compared against a recomputed plan dose at all.
    struct Integrity {
        bool usable = false;
        std::string reason;    ///< Why it is unusable; empty when usable.
    };

    /**
     * Robust median-ratio fit of `vendor` against `ours`. The two grids may differ in spacing,
     * origin and orientation: `ours` is sampled at the patient-space positions of the `vendor`
     * voxel centres, with no extrapolation outside its grid (those voxels are skipped).
     *
     * Takes clean inputs: the RTDOSE integrity gate is checkVendorRtDose(), run by the caller.
     * Structurally broken input (empty volumes, invalid options) throws std::invalid_argument; a
     * degenerate grid that cannot be mapped is reported as !ok with `problem`, as is everything
     * else (no voxels selected, too few survivors, degenerate dose).
     */
    static Estimate estimate(const DoseMatrix& vendor, const DoseMatrix& ours,
                             const Options& options);
    /// estimate() with the default Options (the brace form cannot be a default argument here:
    /// Options is still incomplete at that point in the class body).
    static Estimate estimate(const DoseMatrix& vendor, const DoseMatrix& ours) {
        return estimate(vendor, ours, Options{});
    }

    /**
     * RTDOSE integrity gate, run before any comparison. Refuses - with the reason to show the user
     * - the cases where a vendor/OptiRad ratio would be meaningless rather than merely inaccurate:
     *
     * - DoseType other than PHYSICAL (REFLECTED, DEGRADED, ... are not deliverable dose);
     * - DoseUnits other than GY: the importer multiplies the stored pixels by DoseGridScaling and
     *   treats the result as Gy; a cGy or MU file would be off by 100 or not a dose at all, and the
     *   ratio fit would refuse with a misleading "not enough overlap" message instead of this one;
     * - DoseSummationType other than PLAN. OptiRad recomputes the whole plan of all beams for the
     *   whole course, and the recomputation is the full course (the RTPLAN's per-fraction
     *   BeamMeterset becomes whole-course weights through machineMuPerWeight()), which is what a
     *   PLAN summation carries; a BEAM/FRACTION/IORT summation is a different quantity. A common
     *   fraction count cancels in the ratio, so no fraction normalisation is applied or needed.
     * - missing, non-finite or non-positive DoseGridScaling: the importer defaults it to 1.0, which
     *   would silently compare against a dose in the wrong unit;
     * - no ReferencedRTPlanSequence, or one whose ReferencedSOPInstanceUID is not the imported
     *   RTPLAN: the dose belongs to another plan (the JOHN_DOE_LUNG case, where the RTDOSE pointed
     *   at a plan UID absent from the folder - a MIM subtraction file);
     * - a FrameOfReferenceUID different from the CT series the patient grid came from, which would
     *   make the patient-space mapping between the two dose grids meaningless.
     */
    static Integrity checkVendorRtDose(const DicomContext& context, const ImportedPlan& plan);

    /**
     * Prescription-sanity arm of the RTDOSE gate, run after checkVendorRtDose() on the loaded
     * vendor dose. Refuses an RTDOSE whose maximum is implausibly far below the plan's
     * prescription.
     *
     * A whole-course PLAN summation always contains the prescription: the prescription is the dose
     * level the target is meant to receive and the plan's hot spot sits at or above it. The
     * Burdenko cohort's empirical floor is 0.968x (Burdenko-019: RTDOSE max 65.47 Gy against a
     * 67.65 Gy prescription; the other clean patients ran 62.4-69.1 Gy against 60-66 Gy Rx, at or
     * above their own Rx). A grid whose maximum is far below the
     * prescription is therefore not the plan's whole-course dose at all - it is a partial or
     * boost-only grid (Burdenko-029: RTDOSE max 10.53 Gy against a 64 Gy prescription, 0.16x).
     *
     * This cannot be caught by the estimator's MAD/IQR fit-quality gate, and that is the point of
     * checking it here: a partial grid can be internally *consistent* - a uniform scale over the
     * region it covers - so its ratio distribution is tight and the fit comes back green (029
     * returned factor 1.4874 with MAD 2.35 %, under the 2.5 % threshold) while being the wrong
     * reference entirely. The refusal is also the right verdict rather than a poorFit flag: the
     * reference itself is untrustworthy, and no rescaling of the recomputation against a
     * different dose makes physical sense.
     *
     * The check is one-sided (too LOW only): multi-course and boost plans legitimately carry an
     * RTDOSE maximum above the prescription. When the plan carries no prescription (ImportedPlan::
     * prescribedDose <= 0, e.g. an RTPLAN without a target dose reference), the check is skipped -
     * there is nothing to compare against, and the estimator needs the plan's own dose scale
     * downstream anyway.
     */
    static Integrity checkPrescriptionSanity(const DoseMatrix& vendorDose, const ImportedPlan& plan);

    /// The refusal threshold of checkPrescriptionSanity(): vendor max below this fraction of the
    /// prescription is refused. 0.9 leaves a ~7 % margin under the cohort's empirical floor of
    /// 0.968x (Burdenko-019) while still catching the observed partial grids (029 at 0.16x, 030 at
    /// 0.547x); the nearest refusal sits far below the threshold, so the gap between the two
    /// populations is wide.
    static constexpr double kMinVendorMaxToPrescription = 0.9;

    /// Human-readable summary of the selection rule, for the run log and the UI.
    static std::string describeSelection(const Options& options);
};

} // namespace optirad
