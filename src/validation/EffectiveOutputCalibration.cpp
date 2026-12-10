#include "validation/EffectiveOutputCalibration.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

namespace optirad {

namespace {

// Linearly interpolated quantile of a sorted ascending sample (Q1 method, the numpy default):
// q = 0.5 is the median, and for an even count the median is the mean of the two central values.
double quantileSorted(const std::vector<double>& sorted, double q) {
    const size_t n = sorted.size();
    if (n == 0) return std::numeric_limits<double>::quiet_NaN();
    if (n == 1) return sorted.front();
    const double pos = q * static_cast<double>(n - 1);
    const size_t lo = static_cast<size_t>(pos);
    const size_t hi = std::min(lo + 1, n - 1);
    return sorted[lo] + (pos - static_cast<double>(lo)) * (sorted[hi] - sorted[lo]);
}

} // namespace

EffectiveOutputCalibration::Estimate
EffectiveOutputCalibration::estimate(const DoseMatrix& vendor, const DoseMatrix& ours,
                                     const Options& opt) {
    if (vendor.size() == 0 || ours.size() == 0)
        throw std::invalid_argument("EffectiveOutputCalibration: empty dose volume");
    if (!(opt.highDoseFraction > 0.0) || opt.highDoseFraction > 1.0 ||
        !(opt.gradientToleranceFraction >= 0.0) || !(opt.minRatio > 0.0) ||
        !(opt.maxRatio >= opt.minRatio))
        throw std::invalid_argument("EffectiveOutputCalibration: invalid selection options");

    Estimate est;
    const double vendorMax = vendor.getMax();
    if (!(vendorMax > 0.0) || !std::isfinite(vendorMax)) {
        est.problem = "the vendor dose has no positive finite maximum";
        return est;
    }

    const Grid& vGrid = vendor.getGrid();
    const Grid& oGrid = ours.getGrid();
    const auto dims = vGrid.getDimensions();
    const size_t nx = dims[0], ny = dims[1], nz = dims[2];
    const double* vd = vendor.data();
    const double cut = opt.highDoseFraction * vendorMax;
    const double gradTol = opt.gradientToleranceFraction * vendorMax;

    // Pass 1 (serial): high-dose and gradient selection on the vendor grid, then the patient-space
    // mapping of the surviving voxel centres into ours-grid coordinates. Serial because Grid caches
    // its direction matrices lazily and is not thread-safe - the same reason GammaAnalysis maps its
    // reference voxels up front.
    struct Candidate { size_t idx; Vec3 o; };
    std::vector<Candidate> candidates;
    candidates.reserve(vendor.size() / 8 + 16);
    try {
        for (size_t k = 0; k < nz; ++k)
            for (size_t j = 0; j < ny; ++j)
                for (size_t i = 0; i < nx; ++i) {
                    const size_t idx = i + j * nx + k * nx * ny;
                    const double d = vd[idx];
                    if (!(d >= cut) || !std::isfinite(d)) continue;
                    ++est.nHighDose;
                    // Gradient exclusion on the vendor dose: any in-bounds face neighbour further from
                    // this voxel than the tolerance marks a steep local gradient.
                    bool steep = false;
                    auto neighbour = [&](size_t ii, size_t jj, size_t kk) {
                        if (std::abs(vd[ii + jj * nx + kk * nx * ny] - d) > gradTol) steep = true;
                    };
                    if (i > 0) neighbour(i - 1, j, k);
                    if (i + 1 < nx) neighbour(i + 1, j, k);
                    if (j > 0) neighbour(i, j - 1, k);
                    if (j + 1 < ny) neighbour(i, j + 1, k);
                    if (k > 0) neighbour(i, j, k - 1);
                    if (k + 1 < nz) neighbour(i, j, k + 1);
                    if (steep) continue;
                    candidates.push_back({idx, oGrid.patientToVoxel(
                        vGrid.voxelToPatient(Vec3{double(i), double(j), double(k)}))});
                }
    } catch (const std::exception& e) {
        // A degenerate grid (zero spacing, non-invertible direction) throws from the mapping; it is
        // a refusal with a reason, not a crash the GUI thread would inherit.
        est.problem = std::string("the dose grids cannot be mapped: ") + e.what();
        return est;
    }

    if (candidates.empty()) {
        est.problem = "no vendor voxel passed the high-dose and gradient selection";
        return est;
    }

    // Pass 2: sample ours at the mapped positions. DoseMatrix::interpolateAt clamps to its grid, so
    // out-of-grid candidates are rejected by the explicit bounds check first (no extrapolation, as
    // in GammaAnalysis). Reads only: safe to parallelise.
    std::vector<double> ratios(candidates.size(), std::numeric_limits<double>::quiet_NaN());
    const auto oDims = oGrid.getDimensions();
    const double oxMax = static_cast<double>(oDims[0]) - 1.0;
    const double oyMax = static_cast<double>(oDims[1]) - 1.0;
    const double ozMax = static_cast<double>(oDims[2]) - 1.0;
#pragma omp parallel for schedule(static, 256)
    for (long long c = 0; c < static_cast<long long>(candidates.size()); ++c) {
        const Vec3& p = candidates[static_cast<size_t>(c)].o;
        if (!(p[0] >= 0.0 && p[1] >= 0.0 && p[2] >= 0.0) ||
            p[0] > oxMax || p[1] > oyMax || p[2] > ozMax)
            continue;
        const double o = ours.interpolateAt(p[0], p[1], p[2]);
        if (!(o > 0.0) || !std::isfinite(o)) continue;
        const double r = vd[candidates[static_cast<size_t>(c)].idx] / o;
        if (std::isfinite(r) && r >= opt.minRatio && r <= opt.maxRatio)
            ratios[static_cast<size_t>(c)] = r;
    }

    std::vector<double> used;
    used.reserve(ratios.size());
    for (double r : ratios)
        if (!std::isnan(r)) used.push_back(r);
    if (used.size() < opt.minVoxels) {
        est.problem = "only " + std::to_string(used.size()) +
                      " comparable voxels survived (minimum " + std::to_string(opt.minVoxels) +
                      "): the grids or the dose distributions do not overlap enough for a fit";
        return est;
    }

    std::sort(used.begin(), used.end());
    est.factor = quantileSorted(used, 0.5);
    est.p25 = quantileSorted(used, 0.25);
    est.p75 = quantileSorted(used, 0.75);
    est.iqr = est.p75 - est.p25;
    est.nVoxels = used.size();

    std::vector<double> deviations(used.size());
    for (size_t i = 0; i < used.size(); ++i) deviations[i] = std::abs(used[i] - est.factor);
    std::sort(deviations.begin(), deviations.end());
    est.mad = quantileSorted(deviations, 0.5);

    if (!(est.factor > 0.0) || !std::isfinite(est.factor)) {
        est.problem = "the fitted factor is not a positive finite number";
        est.nVoxels = 0;
        return est;
    }
    est.poorFit = est.mad > opt.maxMadFraction * est.factor ||
                  est.iqr > opt.maxIqrFraction * est.factor;
    est.ok = true;
    return est;
}

EffectiveOutputCalibration::Integrity
EffectiveOutputCalibration::checkVendorRtDose(const DicomContext& context, const ImportedPlan& plan) {
    Integrity out;
    auto refuse = [&](const std::string& why) { out.reason = why; return out; };

    if (context.rtDoseSOPInstanceUID.empty())
        return refuse("no RTDOSE was imported");
    if (plan.sopInstanceUID.empty())
        return refuse("the imported RTPLAN has no SOPInstanceUID to match the RTDOSE against");
    if (context.rtDoseDoseType != "PHYSICAL")
        return refuse("RTDOSE DoseType is '" +
                      (context.rtDoseDoseType.empty() ? std::string("<absent>") : context.rtDoseDoseType) +
                      "', not PHYSICAL");
    if (context.rtDoseDoseUnits != "GY")
        return refuse("RTDOSE DoseUnits is '" +
                      (context.rtDoseDoseUnits.empty() ? std::string("<absent>") : context.rtDoseDoseUnits) +
                      "', not GY; OptiRad reads RTDOSE pixel values as Gy");
    if (context.rtDoseDoseSummationType != "PLAN")
        return refuse("RTDOSE DoseSummationType is '" +
                      (context.rtDoseDoseSummationType.empty() ? std::string("<absent>")
                                                                : context.rtDoseDoseSummationType) +
                      "'; OptiRad compares against a whole-plan (PLAN) summation only");
    if (!context.rtDoseHasDoseGridScaling)
        return refuse("RTDOSE has no DoseGridScaling; its dose values cannot be trusted");
    if (!std::isfinite(context.rtDoseDoseGridScaling) || context.rtDoseDoseGridScaling <= 0.0)
        return refuse("RTDOSE DoseGridScaling is not a positive finite number");
    if (context.rtDoseReferencedRTPlanUID.empty())
        return refuse("RTDOSE has no ReferencedRTPlanSequence; it cannot be tied to the imported plan");
    if (context.rtDoseReferencedRTPlanUID != plan.sopInstanceUID)
        return refuse("RTDOSE references plan UID " + context.rtDoseReferencedRTPlanUID +
                      ", not the imported plan " + plan.sopInstanceUID);
    if (!context.frameOfReferenceUID.empty() && !context.rtDoseFrameOfReferenceUID.empty() &&
        context.rtDoseFrameOfReferenceUID != context.frameOfReferenceUID)
        return refuse("RTDOSE FrameOfReferenceUID " + context.rtDoseFrameOfReferenceUID +
                      " differs from the CT series " + context.frameOfReferenceUID);
    out.usable = true;
    return out;
}

EffectiveOutputCalibration::Integrity
EffectiveOutputCalibration::checkPrescriptionSanity(const DoseMatrix& vendorDose,
                                                    const ImportedPlan& plan) {
    Integrity out;
    auto refuse = [&](const std::string& why) { out.reason = why; return out; };

    // No prescription in the plan (no target dose reference, or an RTPLAN that was never loaded):
    // there is no reference level to test against, so the arm is skipped rather than guessed.
    if (!(plan.prescribedDose > 0.0) || !std::isfinite(plan.prescribedDose)) {
        out.usable = true;
        return out;
    }
    const double vendorMax = vendorDose.getMax();
    if (!(vendorMax > 0.0) || !std::isfinite(vendorMax))
        return refuse("the vendor dose has no positive finite maximum");

    if (vendorMax < kMinVendorMaxToPrescription * plan.prescribedDose) {
        char buf[64];
        snprintf(buf, sizeof(buf), "RTDOSE maximum %.2f Gy is %.0f%% of the %.2f Gy prescription",
                 vendorMax, 100.0 * vendorMax / plan.prescribedDose, plan.prescribedDose);
        // "appears to be": the refusal is a strong inference, not a certainty - a multi-course plan
        // whose prescription is per-course while the RTDOSE covers a single course would also trip
        // this arm (still the right verdict for calibration: the grid is not the full-course dose).
        return refuse(std::string(buf) +
                      "; a whole-course PLAN summation reaches at least the prescription, so this "
                      "appears to be a partial or boost-only grid, not the plan's dose");
    }
    out.usable = true;
    return out;
}

std::string EffectiveOutputCalibration::describeSelection(const Options& opt) {
    char buf[256];
    snprintf(buf, sizeof(buf),
             "median of vendor/OptiRad ratios over voxels with vendor dose >= %.1f%% of vendor max and"
             " no face neighbour differing by more than %.1f%% of max, ratios kept in [%.3f, %.3f]",
             100.0 * opt.highDoseFraction, 100.0 * opt.gradientToleranceFraction,
             opt.minRatio, opt.maxRatio);
    return buf;
}

} // namespace optirad
