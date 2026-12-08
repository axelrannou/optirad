#include "ImportedPlanConverter.hpp"
#include "core/Machine.hpp"
#include "core/Plan.hpp"
#include "core/workflow/ArcPipeline.hpp"
#include "sequencing/ArcSequencer.hpp"
#include "sequencing/MlcLeafBounds.hpp"
#include "utils/Logger.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace optirad {

namespace {

/// Gantry travel (degrees, [0, 360)) from `from` to `to` in the given rotation direction.
double travel(double from, double to, bool clockwise) {
    double d = std::fmod(clockwise ? to - from : from - to, 360.0);
    if (d < 0.0) d += 360.0;
    return d > 360.0 - 1e-6 ? 0.0 : d;
}

/// True when two control points carry exactly the same MLC/jaw positions.
/// Both export layouts write such runs: the pair-boundary layout holds a slice's
/// aperture while the gantry travels to the next boundary, and the centre-angle
/// layout repeats the first and last slice's aperture at the arc ends. The
/// Voronoi sampler merges each run into one owner so a slice keeps its exact
/// aperture instead of an average of its neighbours.
///
/// Known limitation, inherent to aperture-run merging and shared by both
/// layouts: two *adjacent slices* that happen to carry an identical aperture
/// (a full-open arc, a jaw-limited field, a static-MLC segment) are
/// indistinguishable from one slice whose aperture is held, and collapse into a
/// single wider slice with one sector index. The delivered aperture-times-MU is
/// preserved by the collapse; only the angular attribution of that MU is coarser
/// than the source plan's. Distinguishing the two would need the layout to be
/// known to the sampler, which an imported RTPLAN does not state.
bool sameAperture(const ImportedControlPoint& a, const ImportedControlPoint& b) {
    return a.bankA == b.bankA && a.bankB == b.bankB &&
           a.jawX == b.jawX && a.jawY == b.jawY;
}

/// Gantry angle `d` degrees from `angle` in the beam's rotation direction.
double advance(double angle, double d, bool clockwise) {
    double a = std::fmod(clockwise ? angle + d : angle - d, 360.0);
    if (a < 0.0) a += 360.0;
    return a;
}

/// One reconstructed slice: the aperture group that owns it and the gantry cell
/// it covers.
struct VoronoiSlice {
    size_t first = 0;   // index of the group's first control point (its aperture owner)
    size_t last = 0;    // index of the group's last control point (its weight owner)
    double width = 0.0; // degrees of gantry travel the slice covers (0 for a gantry hold)
};

/// The Voronoi/boundary-interval tiling of one beam's control points: the
/// aperture groups and the gantry cell each group owns.
///
/// Control point k owns the interval from the midpoint of the previous gap to
/// the midpoint of the next one, the first and last control points extending to
/// the arc ends. Where the last control point of one group and the first of the
/// next share an angle, the MLC transition happens at that angle (a gantry
/// hold), so the hold itself is the boundary; otherwise the boundary is the
/// midpoint of the two angles, which is where a centre-angle layout switches
/// apertures.
///
/// `toVmatSettings` and `toArcSequence` share this tiling so the reported
/// control point spacing and the reconstructed slices cannot disagree.
struct VoronoiTiling {
    std::vector<VoronoiSlice> slices;
    double travel = 0.0;        // degrees from the beam's first to its last control point
    size_t nonDegenerate = 0;   // slices with a non-zero width
};

inline bool isDegenerate(double width) { return width < 1e-6; }

VoronoiTiling voronoiTiling(const ImportedBeam& beam) {
    VoronoiTiling t;
    const auto& cps = beam.controlPoints;
    if (cps.empty()) return t;

    std::vector<size_t> grpStart, grpEnd;   // control-point index ranges [start, end)
    for (size_t k = 0; k < cps.size(); ++k) {
        if (!grpStart.empty() && sameAperture(cps[k], cps[grpStart.back()])) {
            grpEnd.back() = k + 1;
            continue;
        }
        grpStart.push_back(k);
        grpEnd.push_back(k + 1);
    }
    const size_t nGroups = grpStart.size();

    auto groupBoundary = [&](size_t g) {
        const double a = cps[grpEnd[g] - 1].gantryAngle;
        const double b = cps[grpStart[g + 1]].gantryAngle;
        return travel(a, b, beam.clockwise) < 1e-6 ? a
               : advance(a, 0.5 * travel(a, b, beam.clockwise), beam.clockwise);
    };

    for (size_t g = 0; g < nGroups; ++g) {
        VoronoiSlice s;
        s.first = grpStart[g];
        s.last = grpEnd[g] - 1;
        const double angleLo = g == 0 ? cps.front().gantryAngle : groupBoundary(g - 1);
        const double angleHi = g + 1 == nGroups ? cps.back().gantryAngle : groupBoundary(g);
        s.width = travel(angleLo, angleHi, beam.clockwise);
        t.travel += s.width;
        if (!isDegenerate(s.width)) ++t.nonDegenerate;
        t.slices.push_back(s);
    }
    return t;
}

/// Control point spacing of a reconstructed arc: its total gantry travel divided
/// by the number of slices the Voronoi sampler reconstructs from it, so the
/// reported spacing and the reconstructed slices agree by construction. For a
/// uniform layout that is exactly the slice spacing: the pair-boundary layout's
/// zero-travel boundary pairs add no travel, and the centre-angle layout's
/// half-width steps at the arc ends are the first and last slices of the same
/// travel, whatever the slice count (a plain mean over the raw steps, or the
/// median of the moving ones, both mis-state a 2-slice centre-angle arc).
///
/// For a non-uniform arc this is the MEAN slice width, not a per-slice
/// guarantee: the reconstructed slices are wider and narrower than it.
inline double tilingSpacing(const VoronoiTiling& t) {
    return t.nonDegenerate > 0 ? t.travel / static_cast<double>(t.nonDegenerate) : 0.0;
}

/// `ImportedPlanConverter::toVmatSettings`, optionally reporting the per-arc
/// Voronoi tiling the spacing was derived from (in arc order). Callers that need
/// the reconstructed slice counts pass a vector and avoid re-grouping the
/// control points.
VmatSettings vmatSettingsOf(const ImportedPlan& imported, std::vector<VoronoiTiling>* outTilings) {
    VmatSettings s;
    s.arcs.clear();
    if (outTilings) outTilings->clear();
    double cpSpacing = std::numeric_limits<double>::infinity();
    for (const auto& beam : imported.beams) {
        if (!beam.isArc) continue;
        ArcSpec arc;
        arc.startAngle = beam.controlPoints.front().gantryAngle;
        arc.stopAngle = beam.controlPoints.back().gantryAngle;
        arc.clockwise = beam.clockwise;
        arc.couchAngle = beam.couchAngle;
        arc.collimatorAngle = beam.collimatorAngle;
        s.arcs.push_back(arc);
        VoronoiTiling t = voronoiTiling(beam);
        cpSpacing = std::min(cpSpacing, tilingSpacing(t));
        if (outTilings) outTilings->push_back(std::move(t));
    }
    if (s.arcs.empty() || !(cpSpacing > 1e-6)) return s;
    s.controlPointSpacingDeg = cpSpacing;
    s.optimizationSpacingDeg = VmatSettings::deriveOptimizationSpacingDeg(cpSpacing);
    return s;
}

} // namespace

Aperture ImportedPlanConverter::collimatedAperture(const ImportedControlPoint& cp,
                                                   const std::vector<double>& leafBoundaries) {
    const size_t pairs = leafBoundaries.size() >= 2 ? leafBoundaries.size() - 1 : 0;
    const bool hasLeaves = cp.bankA.size() == pairs && cp.bankB.size() == pairs;
    Aperture ap;
    ap.bankA.resize(pairs);
    ap.bankB.resize(pairs);
    for (size_t i = 0; i < pairs; ++i) {
        const double a0 = hasLeaves ? cp.bankA[i] : cp.jawX[0];
        const double b0 = hasLeaves ? cp.bankB[i] : cp.jawX[1];
        double a = std::max(a0, cp.jawX[0]);
        double b = std::min(b0, cp.jawX[1]);
        const bool shielded = leafBoundaries[i + 1] <= cp.jawY[0] || leafBoundaries[i] >= cp.jawY[1];
        if (shielded || b <= a) a = b = std::clamp(0.5 * (a0 + b0), cp.jawX[0], cp.jawX[1]);
        ap.bankA[i] = a;
        ap.bankB[i] = b;
    }
    return ap;
}

VmatSettings ImportedPlanConverter::toVmatSettings(const ImportedPlan& imported) {
    return vmatSettingsOf(imported, nullptr);
}

std::string ImportedPlanConverter::suggestMachine(const ImportedPlan& imported) {
    std::string suggestion;
    for (const auto& b : imported.beams) {
        if (!b.radiationType.empty() && b.radiationType != "PHOTON") return {};
        if (std::abs(b.nominalEnergy - 6.0) > 0.5) return {};
        const std::string machine = b.fff ? "TrueBeamSTx_6FFF" : "TrueBeamSTx_6X";
        if (!suggestion.empty() && suggestion != machine) return {};
        suggestion = machine;
    }
    return suggestion;
}

void ImportedPlanConverter::applyToPlanConfig(const ImportedPlan& imported, PlanConfig& config) {
    if (const std::string machine = suggestMachine(imported); !machine.empty()) config.machineName = machine;
    if (imported.numFractions > 0) config.numFractions = imported.numFractions;
    config.isocenter = imported.isocenter();
    if (imported.prescribedDose > 0.0) config.prescribedDose = imported.prescribedDose;

    if (imported.hasArcs()) {
        config.deliveryMode = DeliveryMode::VMAT;
        config.vmat = toVmatSettings(imported);
        return;
    }
    config.deliveryMode = DeliveryMode::SMLC;
    config.gantryAngles.clear();
    config.couchAngles.clear();
    config.collimatorAngles.clear();
    for (const auto& beam : imported.beams) {
        config.gantryAngles.push_back(beam.controlPoints.front().gantryAngle);
        config.couchAngles.push_back(beam.couchAngle);
        config.collimatorAngles.push_back(beam.collimatorAngle);
    }
}

ArcSequenceResult ImportedPlanConverter::toArcSequence(const ImportedPlan& imported, const Plan& plan) {
    VmatSettings settings = toVmatSettings(imported);
    if (plan.isVmat() && plan.getVmatSettings().arcs.size() == settings.arcs.size() &&
        plan.getVmatSettings().optimizationSpacingDeg > 0.0)
        settings.optimizationSpacingDeg = plan.getVmatSettings().optimizationSpacingDeg;
    const std::vector<ArcSector> sectors = ArcGeometry::sectors(settings);
    const double muPerWeight = ArcPipeline::machineMuPerWeight(plan);

    ArcSequenceResult result;
    size_t arcIndex = 0, firstSector = 0;
    for (const auto& beam : imported.beams) {
        if (!beam.isArc) continue;
        const ArcSpec& arc = settings.arcs[arcIndex];
        size_t sectorsInArc = 0;
        while (firstSector + sectorsInArc < sectors.size() && sectors[firstSector + sectorsInArc].arcIndex == arcIndex)
            ++sectorsInArc;
        const double sectorWidth = sectorsInArc > 0 ? sectors[firstSector].width : arc.span();

        const auto& cps = beam.controlPoints;
        // Voronoi/boundary-interval sampling, shared with toVmatSettings (see VoronoiTiling):
        // each aperture group owns a gantry cell, and the MU of a slice is the meterset
        // delivered up to the group's LAST control point minus the previous group's, so
        // delivery during a gantry hold (a zero-width cell) is credited to the slice that
        // owns the hold.
        const VoronoiTiling tiling = voronoiTiling(beam);

        double offset = 0.0;
        double pendingMu = 0.0;   // MU delivered while the gantry stands still, given to the next slice
        double prevW = 0.0;       // cumulative weight of the previous group
        const size_t arcFirstCp = result.controlPoints.size();   // first slice emitted by this arc
        for (const VoronoiSlice& slice : tiling.slices) {
            const double wG = cps[slice.last].cumulativeWeight;
            const double mu = std::max(0.0, wG - prevW) * beam.metersetMU / muPerWeight;
            prevW = wG;

            if (isDegenerate(slice.width)) { pendingMu += mu; continue; }
            const double width = slice.width;

            DeliveredControlPoint dcp;
            dcp.geometry.arcIndex = arcIndex;
            dcp.geometry.offset = offset + 0.5 * width;
            dcp.geometry.width = width;
            dcp.geometry.gantryAngle = arc.angleAt(dcp.geometry.offset);
            dcp.geometry.couchAngle = arc.couchAngle;
            dcp.geometry.collimatorAngle = arc.collimatorAngle;
            const size_t local = std::min(sectorsInArc > 0 ? sectorsInArc - 1 : 0,
                                          static_cast<size_t>(dcp.geometry.offset / sectorWidth));
            dcp.geometry.sectorIndex = firstSector + local;

            dcp.aperture = collimatedAperture(cps[slice.first], beam.leafBoundaries);
            dcp.mu = mu + pendingMu;
            pendingMu = 0.0;
            dcp.aperture.weight = dcp.mu;
            dcp.aperture.segmentIndex = static_cast<int>(result.controlPoints.size());
            dcp.leafPairBoundariesZ = beam.leafBoundaries;
            result.controlPoints.push_back(std::move(dcp));
            offset += width;
        }
        // MU still held after the last group was placed: it was delivered while the gantry
        // stood still at the end of THIS arc, so it belongs to this arc's last emitted slice.
        // result.controlPoints.back() would be wrong whenever the arc emitted nothing and a
        // previous arc exists — that MU would silently be credited to another beam.
        if (pendingMu > 0.0) {
            if (result.controlPoints.size() > arcFirstCp) {
                auto& last = result.controlPoints.back();
                last.mu += pendingMu;
                last.aperture.weight = last.mu;
            } else {
                // No slice of this arc survived the degenerate-cell filter: the MU cannot be
                // delivered and is not credited to another arc. It is lost from the sequence,
                // so it must not stay silent.
                Logger::warn("ImportedPlanConverter: arc " + std::to_string(arcIndex + 1) +
                             " (beam '" + beam.name + "') carries " + std::to_string(pendingMu) +
                             " weight units of meterset at a gantry hold with no slice to deliver "
                             "it; the MU is left out of the reconstructed sequence");
            }
        }
        firstSector += sectorsInArc;
        ++arcIndex;
    }
    ArcSequencer::computeTiming(result, ArcPipeline::deliveryConstraints(plan));
    return result;
}

std::vector<std::string> ImportedPlanConverter::arcPlanMismatches(const ImportedPlan& imported, const Plan& plan) {
    std::vector<std::string> m;
    if (!imported.hasArcs()) {
        m.push_back("the RTPLAN has no arc beams");
        return m;
    }
    if (!plan.isVmat()) {
        m.push_back("the plan is not a VMAT plan");
        return m;
    }
    auto angleDiff = [](double a, double b) {
        const double d = std::fmod(std::abs(a - b), 360.0);
        return std::min(d, 360.0 - d);
    };
    constexpr double tolDeg = 1e-3;
    std::vector<VoronoiTiling> tilings;
    const VmatSettings importedSettings = vmatSettingsOf(imported, &tilings);
    const auto& want = importedSettings.arcs;
    const auto& have = plan.getVmatSettings().arcs;
    const double planSpacing = plan.getVmatSettings().controlPointSpacingDeg;
    if (want.size() != have.size()) {
        m.push_back("the plan has " + std::to_string(have.size()) + " arc(s), the RTPLAN " +
                    std::to_string(want.size()));
    } else {
        // Delivery grid. The plan builds `max(1, lround(span / controlPointSpacingDeg))` uniform
        // slices per arc (ArcGeometry::controlPoints) while the RTPLAN reconstructs one slice per
        // non-degenerate Voronoi cell. `controlPointSpacingDeg` is ONE scalar for the whole plan —
        // the FINEST arc's mean, see `vmatSettingsOf` — so it cannot equal every arc's mean when
        // the arcs differ, and comparing it against each arc's own count would reject plans that
        // were derived from this very RTPLAN. What the check can answer is "could this scalar
        // plausibly BE this RTPLAN's spacing?", and per arc that is an interval: the plan builds n
        // slices for a span s when lround(s / p) == n, i.e. s / (n + 0.5) < p <= s / (n - 0.5).
        // The left end is OPEN and the right one CLOSED because std::lround breaks halves away
        // from zero: s / p exactly n + 0.5 rounds up to n + 1, while n - 0.5 rounds up to n.
        // A spacing inside NO arc's interval cannot have come from this RTPLAN and is a hard
        // mismatch. A spacing that describes one arc but not another only says the arcs differ;
        // `toArcSequence` delivers the RTPLAN's own slices whatever the plan's uniform grid holds
        // (ArcPipeline::prepareSequence builds the control-point STF from that sequence, not from
        // ArcGeometry::controlPoints), so the computed dose is unaffected and the plan is
        // legitimate: a warning, not a mismatch.
        // Only meaningful once the arc sets line up, hence this branch.
        struct ArcGrid {
            size_t arc = 0;
            double lo = 0.0, hi = 0.0;  // spacings reproducing this arc's count (open left, closed right)
            long planCount = 0;         // control points the plan's grid builds over this arc
            size_t importedCount = 0;   // slices the RTPLAN reconstructs for this arc
        };
        std::vector<ArcGrid> grids;
        for (size_t a = 0; a < want.size(); ++a) {
            const auto& w = want[a];
            const auto& h = have[a];
            const bool geometryDiffers =
                angleDiff(w.startAngle, h.startAngle) > tolDeg || angleDiff(w.stopAngle, h.stopAngle) > tolDeg ||
                w.clockwise != h.clockwise || std::abs(w.span() - h.span()) > tolDeg;
            if (geometryDiffers)
                m.push_back("arc " + std::to_string(a + 1) + " gantry range or direction differs from the RTPLAN");
            if (angleDiff(w.couchAngle, h.couchAngle) > tolDeg)
                m.push_back("arc " + std::to_string(a + 1) + " couch angle differs from the RTPLAN");
            if (angleDiff(w.collimatorAngle, h.collimatorAngle) > tolDeg)
                m.push_back("arc " + std::to_string(a + 1) + " collimator angle differs from the RTPLAN");
            // An arc whose geometry already differs has no grid to compare: the plan would build
            // its control points over the PLAN's span, so a count message on top of the geometry
            // one would just restate the same disagreement.
            if (geometryDiffers) continue;
            const double span = h.span();
            const double n = static_cast<double>(tilings[a].nonDegenerate);
            ArcGrid g;
            g.arc = a;
            g.importedCount = tilings[a].nonDegenerate;
            g.planCount = std::max(1L, std::lround(span / std::max(planSpacing, 1e-6)));
            if (g.importedCount == 0) {
                // Every reconstructed slice of this arc has zero width (a parked arc): the plan
                // always builds at least one control point, so no spacing reproduces it.
                g.lo = std::numeric_limits<double>::infinity();
                g.hi = -std::numeric_limits<double>::infinity();
            } else if (g.importedCount == 1) {
                // The plan clamps its count to at least one control point, so every spacing above
                // span / 1.5 builds exactly one: the interval is open above instead of ending at
                // the naive ceiling span / (n - 0.5) = 2 * span, which would exclude coarser plans.
                g.lo = span / (n + 0.5);
                g.hi = std::numeric_limits<double>::infinity();
            } else {
                g.lo = span / (n + 0.5);
                g.hi = span / (n - 0.5);
            }
            grids.push_back(g);
        }
        // The spacings that satisfy EVERY arc at once: the intersection of the per-arc intervals,
        // open on the left because each interval is. Advice naming a single value is only honest
        // when that set is non-empty; the plan has one scalar spacing, so a per-arc mean would
        // break the other arcs.
        double sharedLo = 0.0, sharedHi = std::numeric_limits<double>::infinity();
        bool anyInside = false;
        for (const auto& g : grids) {
            sharedLo = std::max(sharedLo, g.lo);
            sharedHi = std::min(sharedHi, g.hi);
            if (planSpacing > g.lo && planSpacing <= g.hi) anyInside = true;
        }
        const bool sharedSpacingExists = sharedLo < sharedHi;
        for (const auto& g : grids) {
            if (planSpacing > g.lo && planSpacing <= g.hi) continue;
            const std::string head = "arc " + std::to_string(g.arc + 1) + ": the plan's " +
                                     std::to_string(planSpacing) + " deg control point spacing builds " +
                                     std::to_string(g.planCount) + " control points, the RTPLAN reconstructs " +
                                     std::to_string(g.importedCount) + " slices";
            if (anyInside) {
                Logger::warn("ImportedPlanConverter: " + head + " for this arc. The plan's spacing does"
                             " describe another arc of this RTPLAN, so its arcs have differing control"
                             " point spacing and the plan's uniform grid approximates this one; the"
                             " delivered slices are still the RTPLAN's own, so the dose is unaffected");
                continue;
            }
            std::string msg = head + " — build the plan with 'plan --from-rtplan' / 'Apply RTPLAN settings'";
            if (sharedSpacingExists) {
                const double mean = tilingSpacing(tilings[g.arc]);
                const double v = (mean > sharedLo && mean <= sharedHi)
                                     ? mean
                                     : (std::isfinite(sharedHi) ? 0.5 * (sharedLo + sharedHi)
                                                                : 1.25 * sharedLo);
                msg += ", or set the control point spacing to " + std::to_string(v) + " deg";
            } else if (std::any_of(grids.begin(), grids.end(),
                                   [](const ArcGrid& g) { return g.importedCount == 0; })) {
                // An empty interval from a parked arc, not from arc-to-arc heterogeneity: say so,
                // because "differing spacing" would mis-attribute the cause on a single-arc plan.
                msg += "; the RTPLAN reconstructs an arc with no deliverable slice, which no"
                       " control point spacing can reproduce";
            } else {
                msg += "; this RTPLAN's arcs have differing control point spacing, so no single value"
                       " reproduces them all";
            }
            m.push_back(msg);
        }
    }
    if (imported.numFractions > 0 && plan.getNumOfFractions() != imported.numFractions)
        m.push_back("the plan has " + std::to_string(plan.getNumOfFractions()) + " fraction(s), the RTPLAN " +
                    std::to_string(imported.numFractions));
    const auto& isoCenters = plan.getStfProperties().isoCenters;
    if (const auto iso = imported.isocenter()) {
        if (isoCenters.empty()) {
            m.push_back("the plan has no isocenter");
        } else {
            const auto& p = isoCenters.front();
            const double d = std::sqrt(std::pow(p[0] - (*iso)[0], 2) + std::pow(p[1] - (*iso)[1], 2) +
                                       std::pow(p[2] - (*iso)[2], 2));
            if (d > 0.1) m.push_back("the plan isocenter is " + std::to_string(d) + " mm from the RTPLAN's");
        }
    }
    return m;
}

std::vector<LeafSequenceResult> ImportedPlanConverter::toLeafSequences(const ImportedPlan& imported,
                                                                      const Plan& plan) {
    const double muPerWeight = ArcPipeline::machineMuPerWeight(plan);
    std::vector<LeafSequenceResult> out;
    for (const auto& beam : imported.beams) {
        if (beam.isArc) continue;
        LeafSequenceResult seq;
        seq.beamIndex = out.size();
        seq.leafPairBoundariesZ = beam.leafBoundaries;
        const auto& cps = beam.controlPoints;
        for (size_t k = 0; k + 1 < cps.size(); ++k) {
            const double dw = cps[k + 1].cumulativeWeight - cps[k].cumulativeWeight;
            if (dw <= 1e-9) continue;
            Aperture ap = collimatedAperture(cps[k], beam.leafBoundaries);
            ap.weight = dw * beam.metersetMU / muPerWeight;
            ap.segmentIndex = static_cast<int>(seq.segments.size());
            seq.totalMU += ap.weight;
            seq.segments.push_back(std::move(ap));
        }
        out.push_back(std::move(seq));
    }
    return out;
}

std::vector<std::string> ImportedPlanConverter::validate(const ImportedPlan& imported, const Machine& machine) {
    std::vector<std::string> w;
    if (imported.patientPosition != "HFS")
        w.push_back("patient position " + imported.patientPosition + ": leaf directions assume HFS");
    if (imported.hasMultipleIsocenters())
        w.push_back("several isocenters: optirad uses the first beam's isocenter for every beam");
    bool hasStatic = false;
    for (const auto& b : imported.beams) hasStatic |= !b.isArc;
    if (imported.hasArcs() && hasStatic)
        w.push_back("plan mixes arcs and static beams: the static beams are ignored in VMAT mode");

    const auto& geo = machine.getGeometry();
    const std::vector<double> machineBounds = buildMlcLeafBounds(geo);
    for (const auto& b : imported.beams) {
        const std::string tag = "beam '" + b.name + "': ";
        if (!b.radiationType.empty() && b.radiationType != "PHOTON")
            w.push_back(tag + b.radiationType + " beams are not supported");
        if (b.fff != machine.getMeta().isFFF())
            w.push_back(tag + (b.fff ? "flattening-filter-free beam, the machine model is flattened"
                                     : "flattened beam, the machine model is flattening-filter free"));
        if (b.nominalEnergy > 0.0 && machine.getData().energy > 0.0 &&
            std::abs(b.nominalEnergy - machine.getData().energy) > 0.5)
            w.push_back(tag + std::to_string(b.nominalEnergy) + " MV beam, the machine model is " +
                        std::to_string(machine.getData().energy) + " MV");
        double normalizedCollimator = std::fmod(b.collimatorAngle, 360.0);
        if (normalizedCollimator > 180.0) normalizedCollimator -= 360.0;
        if (normalizedCollimator < -180.0) normalizedCollimator += 360.0;
        if (normalizedCollimator < geo.collimatorRange[0] - 1e-3 ||
            normalizedCollimator > geo.collimatorRange[1] + 1e-3)
            w.push_back(tag + "collimator " + std::to_string(b.collimatorAngle) +
                        " deg is outside the machine's supported range");
        if (std::abs(b.couchAngle) > 1e-3)
            w.push_back(tag + "couch " + std::to_string(b.couchAngle) + " deg: IEC couch convention not verified");
        if (machine.getSAD() > 0.0 && std::abs(b.sad - machine.getSAD()) > 0.5)
            w.push_back(tag + "SAD " + std::to_string(b.sad) + " mm differs from the machine's " +
                        std::to_string(machine.getSAD()) + " mm");
        if (geo.doseRateMUPerMin > 0.0 && b.doseRateMUPerMin > geo.doseRateMUPerMin + 0.5)
            w.push_back(tag + "dose rate " + std::to_string(b.doseRateMUPerMin) + " MU/min exceeds the machine's " +
                        std::to_string(geo.doseRateMUPerMin) + " MU/min");
        if (!b.machineName.empty() && b.machineName != machine.getName())
            w.push_back(tag + "planned on '" + b.machineName + "', recomputed with '" + machine.getName() + "'");

        if (b.leafBoundaries.empty() || b.controlPoints.front().bankA.empty()) {
            w.push_back(tag + "no MLCX leaves, the field is shaped by the jaws only");
        } else if (b.leafBoundaries.size() != machineBounds.size()) {
            w.push_back(tag + std::to_string(b.leafBoundaries.size() - 1) + " leaf pairs, the machine has " +
                        std::to_string(machineBounds.empty() ? 0 : machineBounds.size() - 1));
        } else {
            double maxDiff = 0.0;
            for (size_t i = 0; i < machineBounds.size(); ++i)
                maxDiff = std::max(maxDiff, std::abs(b.leafBoundaries[i] - machineBounds[i]));
            if (maxDiff > 0.1)
                w.push_back(tag + "leaf boundaries differ from the machine's by up to " + std::to_string(maxDiff) + " mm");
        }

        int partial = 0;
        for (const auto& cp : b.controlPoints)
            for (size_t i = 0; i + 1 < b.leafBoundaries.size(); ++i) {
                const double lo = b.leafBoundaries[i], hi = b.leafBoundaries[i + 1];
                if ((cp.jawY[0] > lo && cp.jawY[0] < hi) || (cp.jawY[1] > lo && cp.jawY[1] < hi)) { ++partial; break; }
            }
        if (partial > 0)
            w.push_back(tag + "a Y jaw cuts through a leaf pair at " + std::to_string(partial) +
                        " control point(s); the partly covered pair is kept fully open");

        if (!b.isArc) {
            bool dynamic = false;
            for (size_t k = 0; k + 1 < b.controlPoints.size(); ++k)
                if (b.controlPoints[k + 1].cumulativeWeight > b.controlPoints[k].cumulativeWeight &&
                    (b.controlPoints[k].bankA != b.controlPoints[k + 1].bankA ||
                     b.controlPoints[k].bankB != b.controlPoints[k + 1].bankB))
                    dynamic = true;
            if (dynamic)
                w.push_back(tag + "leaves move while the beam is on (sliding window); each segment uses its "
                                  "starting aperture");
        }
    }
    return w;
}

} // namespace optirad
