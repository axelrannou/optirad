#include "validation/DoseDecisionMetrics.hpp"

#include "utils/Logger.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>

namespace optirad {

namespace {

/// Endpoint labels in report order: dose endpoints (Gy) then volume endpoints (%).
const std::vector<std::string>& doseLabels() {
    static const std::vector<std::string> v = {"min", "max", "mean", "D2", "D5", "D50", "D95", "D98"};
    return v;
}
const std::vector<std::string>& volumeLabels() {
    static const std::vector<std::string> v = {"V20", "V40", "V50", "V60"};
    return v;
}

DvhEndpointDelta makeDelta(const std::string& label, double reference, double evaluated) {
    DvhEndpointDelta d;
    d.label = label;
    d.reference = reference;
    d.evaluated = evaluated;
    d.absolute = evaluated - reference;
    d.relative = std::abs(reference) > 1e-12 ? 100.0 * (evaluated - reference) / reference : 0.0;
    return d;
}

/**
 * Target test matching `PlanAnalysis::computeStats` EXACTLY, because that is the code that decides
 * whether CI/HI get filled at all. Do NOT "clean this up" into `Structure::isTarget()`.
 *
 * This codebase has THREE different target predicates, not two, and they are not equivalent. Named
 * by function rather than by line number on purpose: the line anchors here have drifted three times
 * in one session, and a stale pointer in a comment whose whole job is "do not unify these" is worse
 * than no pointer.
 *
 *  - EXACT-SET (this one). `type contains "TARGET"` OR `name contains PTV/CTV/GTV`. Produced by the
 *      local `isTarget` inside `PlanAnalysis::computeStats` (which gates CI/HI) and re-derived by
 *      the identical local inside `PlanAnalysis::print`. Both are locals, not a shared helper, so
 *      grep for `find("TARGET")` in PlanAnalysis.cpp to find them.
 *  - `Structure::isTarget()` (Structure.hpp). `type contains TARGET/PTV/CTV/GTV` OR `name contains
 *      PTV/CTV/GTV`. Callers: `OptimizationPanel.cpp`, `OptimizationLogging.cpp`,
 *      `NormalTissueObjective.cpp`, `ObjectiveBuilder.cpp` — the OPTIMISATION side of the app.
 *  - NAME-ONLY. `name contains PTV/CTV/GTV`, type never consulted. Defined as local lambdas in
 *      `DoseStatsPanel.cpp` and `StructureRenderer.cpp` (colouring / diff-sign decisions). This is
 *      the third predicate; it is NOT `Structure::isTarget()` and does not call it.
 *
 * The difference that matters here is the TYPE field: `Structure::isTarget()` also accepts type
 * "PTV"/"CTV"/"GTV", the exact-set one accepts only type "TARGET", and the name-only one ignores
 * type entirely. A structure with type "PTV" and a name like "Target A" is a target to the renderer
 * and NOT to PlanAnalysis - so PlanAnalysis leaves its homogeneityIndex at 0. If this predicate
 * adopted `Structure::isTarget()` semantics, `computeDvhDeltas` would emit CI/HI delta rows for a
 * structure whose indices were never computed, reporting a spurious 0 -> 0 "index" rather than
 * failing.
 *
 * This one must keep matching the PRODUCER. Unifying the predicates is a separate, already-declined
 * item; if it is ever done, the producer has to move with it.
 */
bool isTargetStats(const StructureDoseStats& s) {
    return s.type.find("TARGET") != std::string::npos ||
           s.name.find("PTV") != std::string::npos ||
           s.name.find("CTV") != std::string::npos ||
           s.name.find("GTV") != std::string::npos;
}

} // namespace

bool readEndpoint(const StructureDoseStats& s, const std::string& label, double& value) {
    if (label == "min")  { value = s.minDose;  return true; }
    if (label == "max")  { value = s.maxDose;  return true; }
    if (label == "mean") { value = s.meanDose; return true; }
    if (label == "D2")   { value = s.d2;       return true; }
    if (label == "D5")   { value = s.d5;       return true; }
    if (label == "D50")  { value = s.d50;      return true; }
    if (label == "D95")  { value = s.d95;      return true; }
    if (label == "D98")  { value = s.d98;      return true; }
    if (label == "V20")  { value = s.v20;      return true; }
    if (label == "V40")  { value = s.v40;      return true; }
    if (label == "V50")  { value = s.v50;      return true; }
    if (label == "V60")  { value = s.v60;      return true; }
    if (label == "CI")   { value = s.conformityIndex;   return true; }
    if (label == "HI")   { value = s.homogeneityIndex;  return true; }
    return false;
}

const DvhEndpointDelta* StructureDvhDelta::find(const std::string& label) const {
    for (const auto& e : endpoints) if (e.label == label) return &e;
    for (const auto& e : indices)   if (e.label == label) return &e;
    return nullptr;
}

DvhDeltaReport computeDvhDeltas(const DoseMatrix& reference,
                                const DoseMatrix& evaluated,
                                const PatientData& patient,
                                const Grid& doseGrid,
                                double prescribedDose) {
    const auto refStats = PlanAnalysis::computeStats(reference, patient, doseGrid, prescribedDose);
    const auto evalStats = PlanAnalysis::computeStats(evaluated, patient, doseGrid, prescribedDose);

    std::map<std::string, const StructureDoseStats*> evalByName;
    for (const auto& s : evalStats) evalByName[s.name] = &s;

    DvhDeltaReport report;
    for (const auto& ref : refStats) {
        const auto it = evalByName.find(ref.name);
        if (it == evalByName.end()) {
            Logger::warn("computeDvhDeltas: structure '" + ref.name + "' missing from the evaluated plan");
            continue;
        }
        const StructureDoseStats& ev = *it->second;

        StructureDvhDelta sd;
        sd.name = ref.name;
        sd.numVoxels = ref.numVoxels;

        for (const auto& label : doseLabels()) {
            double r = 0.0, e = 0.0;
            if (!readEndpoint(ref, label, r) || !readEndpoint(ev, label, e)) continue;
            const DvhEndpointDelta d = makeDelta(label, r, e);
            report.maxAbsRelativeDoseDeltaPercent =
                std::max(report.maxAbsRelativeDoseDeltaPercent, std::abs(d.relative));
            sd.endpoints.push_back(d);
        }
        for (const auto& label : volumeLabels()) {
            double r = 0.0, e = 0.0;
            if (!readEndpoint(ref, label, r) || !readEndpoint(ev, label, e)) continue;
            const DvhEndpointDelta d = makeDelta(label, r, e);
            report.maxAbsVolumeDeltaPercent = std::max(report.maxAbsVolumeDeltaPercent, std::abs(d.absolute));
            sd.endpoints.push_back(d);
        }

        // Quality indices only carry meaning for targets, matching PlanAnalysis.
        if (isTargetStats(ref))
            for (const char* label : {"CI", "HI"}) {
                double r = 0.0, e = 0.0;
                if (!readEndpoint(ref, label, r) || !readEndpoint(ev, label, e)) continue;
                sd.indices.push_back(makeDelta(label, r, e));
            }

        report.structures.push_back(std::move(sd));
    }
    return report;
}

DoseResponseFn poissonTcp(double numClonogens, double gammaPerGy) {
    return [numClonogens, gammaPerGy](double d) {
        return std::exp(-numClonogens * std::exp(-gammaPerGy * d));
    };
}

DoseResponseFn lkbNtcp(double d50Gy, double gamma50Percent) {
    // Probit form NTCP(d) = 1/2 erfc((d50 - d) / (sqrt(2) sigma)) with sigma = gamma50 * d50, the
    // usual "gamma50 as the fractional standard deviation" convention. Shape only: no fitted
    // parameter set ships with OptiRad, so nothing derived from this is a clinical probability.
    const double sigma = d50Gy * gamma50Percent / 100.0;
    return [d50Gy, sigma](double d) {
        return 0.5 * std::erfc((d50Gy - d) / (std::sqrt(2.0) * sigma));
    };
}

namespace {

/// Dose grid with a uniform offset added. Sequential by construction: order-independent.
DoseMatrix offsetDose(const DoseMatrix& src, double offsetGy) {
    DoseMatrix out;
    out.setGrid(src.getGrid());
    out.allocate();
    const double* in = src.data();
    double* dst = out.data();
    for (size_t i = 0; i < out.size(); ++i) dst[i] = in[i] + offsetGy;
    return out;
}

/**
 * Endpoint values on the reference grid shifted by a uniform offset, memoised by offset.
 *
 * `PlanAnalysis::computeStats` is the expensive part and it already computes every endpoint of
 * every structure in one pass, so caching the whole stats vector per offset makes the cost
 * proportional to the number of DISTINCT offsets evaluated (~34 for the bisection plus probes),
 * not to distinct offsets x structures x endpoints. Without this, each of the S*E endpoint probes
 * would rebuild a full dose grid (1 GB on a 500^3 cube) and re-run the whole analysis.
 *
 * The prescription is held fixed across offsets: clinically it does not move when the delivered
 * dose is wrong, and CI must be read against the same reference isodose for the offset to mean
 * anything.
 */
class OffsetStats {
public:
    OffsetStats(const DoseMatrix& reference, const PatientData& patient, const Grid& grid,
                double prescribedDose)
        : m_ref(reference), m_patient(patient), m_grid(grid), m_rx(prescribedDose) {}

    /// Value of `endpoint` for `structure` at `offsetGy`; false if the structure/endpoint is absent.
    bool value(double offsetGy, const std::string& structure, const std::string& endpoint,
               double& out) {
        const auto it = m_cache.find(offsetGy);
        const auto* stats = it != m_cache.end()
            ? &it->second
            : &m_cache.emplace(offsetGy, PlanAnalysis::computeStats(offsetDose(m_ref, offsetGy),
                                                                    m_patient, m_grid, m_rx))
                  .first->second;
        for (const auto& s : *stats)
            if (s.name == structure) return readEndpoint(s, endpoint, out);
        out = 0.0;
        return false;
    }

private:
    const DoseMatrix& m_ref;
    const PatientData& m_patient;
    const Grid& m_grid;
    double m_rx;
    std::map<double, std::vector<StructureDoseStats>> m_cache;
};

constexpr int kBisectionIterations = 30;
constexpr double kOffsetBracketGy = 20.0;

} // namespace

DecisionMetricReport computeDoseErrorSensitivity(const DoseMatrix& reference,
                                                 const PatientData& patient,
                                                 const Grid& doseGrid,
                                                 const std::vector<std::string>& endpoints,
                                                 double targetDelta,
                                                 const DoseResponseFn& response,
                                                 double decisionThreshold,
                                                 double prescribedDose) {
    DecisionMetricReport report;
    if (endpoints.empty()) return report;

    OffsetStats stats(reference, patient, doseGrid, prescribedDose);
    const auto baseStats = PlanAnalysis::computeStats(reference, patient, doseGrid, prescribedDose);
    if (baseStats.empty()) {
        Logger::warn("computeDoseErrorSensitivity: no structures with dose samples");
        return report;
    }

    for (const auto& structure : baseStats) {
        for (const auto& endpoint : endpoints) {
            double base = 0.0;
            if (!readEndpoint(structure, endpoint, base)) {
                Logger::warn("computeDoseErrorSensitivity: unknown endpoint '" + endpoint + "'");
                continue;
            }

            bool okUp = false, okDown = false;
            double up = 0.0, down = 0.0;
            okUp = stats.value(1.0, structure.name, endpoint, up);
            okDown = stats.value(-1.0, structure.name, endpoint, down);
            if (!okUp || !okDown) continue;

            EndpointSensitivity sens;
            sens.structure = structure.name;
            sens.endpoint = endpoint;
            sens.referenceValue = base;
            sens.targetDelta = targetDelta;
            sens.slopePerGy = 0.5 * (up - down);
            sens.monotoneIncreasing = sens.slopePerGy >= 0.0;

            // Bisect on the magnitude of the offset along the measured direction. Fixed bracket and
            // fixed iteration count, evaluated sequentially, so the answer is bit-reproducible.
            // NOTE: the direction is probed at +/-1 Gy but bisection assumes monotonicity over the
            // whole [0, 20] Gy bracket. That holds for the Dx and Vx endpoints (order statistics of
            // the sampled doses, monotone under a uniform shift); it does NOT hold for CI, which
            // rises then falls as the dose crosses the fixed prescription. CI/HI are therefore
            // reported only when the bracket happens to be monotone - do not read them as robust.
            const double dir = sens.monotoneIncreasing ? 1.0 : -1.0;
            const double want = std::abs(targetDelta);
            double lo = 0.0, hi = kOffsetBracketGy;
            bool okLo = false, okHi = false;
            double vLo = 0.0, vHi = 0.0;
            okLo = stats.value(dir * lo, structure.name, endpoint, vLo);
            okHi = stats.value(dir * hi, structure.name, endpoint, vHi);
            const double fLo = vLo - base;
            const double fHi = vHi - base;
            if (!okLo || !okHi || want < std::min(fLo, fHi) || want > std::max(fLo, fHi)) {
                sens.requiredDoseOffsetGy = std::numeric_limits<double>::quiet_NaN();
            } else {
                for (int iter = 0; iter < kBisectionIterations; ++iter) {
                    const double mid = 0.5 * (lo + hi);
                    double vM = 0.0;
                    if (!stats.value(dir * mid, structure.name, endpoint, vM)) break;
                    const double fM = vM - base;
                    if (fM > want) hi = mid; else lo = mid;
                }
                sens.requiredDoseOffsetGy = dir * 0.5 * (lo + hi);
            }
            report.sensitivities.push_back(std::move(sens));
        }
    }

    if (response && std::isfinite(decisionThreshold) && decisionThreshold != 0.0) {
        // Offset that moves the response of each structure's mean dose past `decisionThreshold`.
        // Pure function of the offset, fixed bracket, fixed iteration count: deterministic.
        for (const auto& structure : baseStats) {
            DecisionFlipOffset flip;
            flip.structure = structure.name;
            flip.meanDoseGy = structure.meanDose;

            const double base = response(structure.meanDose);
            const double upper = kOffsetBracketGy * 2.0;
            const double rHi = response(structure.meanDose + upper);
            if (std::abs(rHi - base) > std::abs(decisionThreshold) &&
                (rHi - base) * decisionThreshold > 0.0) {
                double lo = 0.0, hi = upper;
                const double target = base + decisionThreshold;
                const bool rising = rHi > base;
                for (int iter = 0; iter < kBisectionIterations; ++iter) {
                    const double mid = 0.5 * (lo + hi);
                    const double r = response(structure.meanDose + mid);
                    if (rising ? r < target : r > target) lo = mid; else hi = mid;
                }
                flip.offsetGy = 0.5 * (lo + hi);
            }
            report.decisionFlipOffsets.push_back(std::move(flip));
        }
    }
    return report;
}

} // namespace optirad
