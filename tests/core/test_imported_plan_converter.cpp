#include <gtest/gtest.h>
#include "core/workflow/ImportedPlanConverter.hpp"
#include "core/workflow/PlanBuilder.hpp"
#include "core/Machine.hpp"
#include "core/PatientData.hpp"
#include "core/Plan.hpp"

namespace optirad::tests {

namespace {

Plan planWith(double sad, int fractions) {
    Plan plan;
    Machine machine;
    MachineMeta meta;
    meta.name = "Test";
    meta.SAD = sad;
    machine.setMeta(meta);
    plan.setMachine(machine);
    plan.setNumOfFractions(fractions);
    return plan;
}

ImportedControlPoint controlPoint(double gantry, double weight, std::vector<double> bankA, std::vector<double> bankB) {
    ImportedControlPoint cp;
    cp.gantryAngle = gantry;
    cp.cumulativeWeight = weight;
    cp.bankA = std::move(bankA);
    cp.bankB = std::move(bankB);
    return cp;
}

// Counter-clockwise arc through gantry 0: 10 -> 6 -> 2 -> 358 -> 354, 100 MU per fraction.
ImportedBeam arcThroughZero() {
    ImportedBeam beam;
    beam.name = "Arc";
    beam.isArc = true;
    beam.clockwise = false;
    beam.collimatorAngle = 45.0;
    beam.metersetMU = 100.0;
    beam.isocenter = {1.0, 2.0, 3.0};
    beam.leafBoundaries = {-5.0, 0.0, 5.0};
    const double gantry[] = {10.0, 6.0, 2.0, 358.0, 354.0};
    for (int k = 0; k < 5; ++k)
        beam.controlPoints.push_back(controlPoint(gantry[k], 0.25 * k, {-1.0 * k, -1.0}, {1.0 * k + 1.0, 1.0}));
    return beam;
}

} // namespace

TEST(ImportedPlanConverterTest, ArcSlicesAreVoronoiCellsAroundControlPoints) {
    ImportedPlan imported;
    imported.beams.push_back(arcThroughZero());
    const Plan plan = planWith(1000.0, 2);   // 50 machine MU per weight unit

    const VmatSettings settings = ImportedPlanConverter::toVmatSettings(imported);
    ASSERT_EQ(settings.arcs.size(), 1u);
    EXPECT_DOUBLE_EQ(settings.arcs[0].startAngle, 10.0);
    EXPECT_DOUBLE_EQ(settings.arcs[0].stopAngle, 354.0);
    EXPECT_FALSE(settings.arcs[0].clockwise);
    EXPECT_NEAR(settings.arcs[0].span(), 16.0, 1e-9);
    // Spacing = total gantry travel / number of reconstructed slices, so it agrees with the
    // tiling below by construction. This fixture is deliberately NON-uniform (the cells come
    // out 2, 4, 4, 4, 2 degrees), so the value is the mean slice width, 16/5 = 3.2 - not a
    // per-slice guarantee. A uniform layout would report its exact slice spacing.
    EXPECT_NEAR(settings.controlPointSpacingDeg, 3.2, 1e-9);
    EXPECT_NEAR(settings.optimizationSpacingDeg, 9.6, 1e-9);   // 3 x 3.2, the multiple nearest 10
    EXPECT_DOUBLE_EQ(settings.arcs[0].collimatorAngle, 45.0);

    // Voronoi sampling: control point k owns the gantry interval from the midpoint of the
    // previous gap to the midpoint of the next one, the first and last extending to the arc
    // ends. Each slice therefore carries its owner's exact aperture, never an average of two.
    // MU follows the cumulative weights: the delta ending at a control point is credited to
    // that control point's cell, so the first cell (weight 0) delivers nothing.
    const ArcSequenceResult seq = ImportedPlanConverter::toArcSequence(imported, plan);
    ASSERT_EQ(seq.controlPoints.size(), 5u);
    const double expectedOffsets[] = {1.0, 4.0, 8.0, 12.0, 15.0};
    const double expectedWidths[] = {2.0, 4.0, 4.0, 4.0, 2.0};
    const double expectedGantry[] = {9.0, 6.0, 2.0, 358.0, 355.0};
    const double expectedMu[] = {0.0, 0.5, 0.5, 0.5, 0.5};
    for (size_t j = 0; j < 5; ++j) {
        const auto& cp = seq.controlPoints[j];
        EXPECT_NEAR(cp.geometry.offset, expectedOffsets[j], 1e-9);
        EXPECT_NEAR(cp.geometry.width, expectedWidths[j], 1e-9);
        EXPECT_NEAR(cp.geometry.gantryAngle, expectedGantry[j], 1e-9);
        EXPECT_DOUBLE_EQ(cp.geometry.collimatorAngle, 45.0);
        EXPECT_NEAR(cp.mu, expectedMu[j], 1e-12);
        EXPECT_NEAR(cp.aperture.bankA[0], -static_cast<double>(j), 1e-12);   // control point j's own aperture
        EXPECT_NEAR(cp.aperture.bankB[0], j + 1.0, 1e-12);
        EXPECT_EQ(cp.leafPairBoundariesZ.size(), 3u);
    }
    EXPECT_NEAR(seq.totalMU, 2.0, 1e-9);
    // The 9.6-degree optimization spacing tiles 16 degrees into two 8-degree sectors, so the
    // last slice (centre offset 15) falls in the second one.
    EXPECT_EQ(seq.controlPoints.back().geometry.sectorIndex, 1u);
}

namespace {

// Three 30-degree slices on a CW arc 0 -> 90, each with a distinct aperture.
struct SliceAp { double a, b; };
const SliceAp kThreeSlices[3] = {{-4, 4}, {-2, 6}, {-5, 1}};
const double kSliceWeights[3] = {0.2, 0.55, 1.0};   // cumulative

// Eclipse-style CENTRE-ANGLE layout (N+2 CPs): CP 0 at the arc start carrying the first
// slice's aperture at weight 0, one CP per slice at its centre angle with the cumulative
// weight, and a final CP at the arc stop repeating the last aperture at full weight.
ImportedBeam centreAngleArc() {
    ImportedBeam beam;
    beam.name = "CentreArc";
    beam.isArc = true;
    beam.clockwise = true;
    beam.metersetMU = 100.0;
    beam.leafBoundaries = {-10.0, 10.0};
    const double centres[3] = {15.0, 45.0, 75.0};
    beam.controlPoints.push_back(controlPoint(0.0, 0.0, {kThreeSlices[0].a}, {kThreeSlices[0].b}));
    for (int k = 0; k < 3; ++k)
        beam.controlPoints.push_back(controlPoint(centres[k], kSliceWeights[k],
                                                  {kThreeSlices[k].a}, {kThreeSlices[k].b}));
    beam.controlPoints.push_back(controlPoint(90.0, 1.0, {kThreeSlices[2].a}, {kThreeSlices[2].b}));
    return beam;
}

// OptiRad PAIR-BOUNDARY layout (2N CPs): CP 0 at the arc start, then at each slice boundary
// a pair of CPs at the same angle and weight carrying the apertures before and after it.
ImportedBeam pairBoundaryArc() {
    ImportedBeam beam;
    beam.name = "PairArc";
    beam.isArc = true;
    beam.clockwise = true;
    beam.metersetMU = 100.0;
    beam.leafBoundaries = {-10.0, 10.0};
    const double ends[3] = {30.0, 60.0, 90.0};
    beam.controlPoints.push_back(controlPoint(0.0, 0.0, {kThreeSlices[0].a}, {kThreeSlices[0].b}));
    for (int k = 0; k < 3; ++k) {
        beam.controlPoints.push_back(controlPoint(ends[k], kSliceWeights[k],
                                                  {kThreeSlices[k].a}, {kThreeSlices[k].b}));
        if (k + 1 < 3)
            beam.controlPoints.push_back(controlPoint(ends[k], kSliceWeights[k],
                                                      {kThreeSlices[k + 1].a}, {kThreeSlices[k + 1].b}));
    }
    return beam;
}

// Checks the three intended slices: centres 15/45/75, widths 30, exact apertures,
// MU from the weight deltas (50 machine MU per weight unit at SAD 1000).
void expectThreeSlices(const ArcSequenceResult& seq) {
    ASSERT_EQ(seq.controlPoints.size(), 3u);
    const double centres[3] = {15.0, 45.0, 75.0};
    const double mu[3] = {0.2 * 100.0 / 50.0, 0.35 * 100.0 / 50.0, 0.45 * 100.0 / 50.0};
    for (size_t j = 0; j < 3; ++j) {
        const auto& cp = seq.controlPoints[j];
        EXPECT_NEAR(cp.geometry.gantryAngle, centres[j], 1e-9) << "slice " << j;
        EXPECT_NEAR(cp.geometry.width, 30.0, 1e-9) << "slice " << j;
        EXPECT_NEAR(cp.mu, mu[j], 1e-9) << "slice " << j;
        EXPECT_DOUBLE_EQ(cp.aperture.bankA[0], kThreeSlices[j].a) << "slice " << j;
        EXPECT_DOUBLE_EQ(cp.aperture.bankB[0], kThreeSlices[j].b) << "slice " << j;
    }
    EXPECT_NEAR(seq.totalMU, 2.0, 1e-9);
}

} // namespace

// (a) A centre-angle (Eclipse N+2) plan reconstructs losslessly under the Voronoi sampler.
// Under the old midpoint-of-interval sampler this would yield 4 slices whose middle two
// apertures are averages of neighbouring slices - the blur the Voronoi sampler fixes.
TEST(ImportedPlanConverterTest, CentreAnglePlanImportsExactlyUnderVoronoiSampler) {
    ImportedPlan imported;
    imported.beams.push_back(centreAngleArc());
    const ArcSequenceResult seq = ImportedPlanConverter::toArcSequence(imported, planWith(1000.0, 2));
    expectThreeSlices(seq);
}

// (b) The pair-boundary layout (OptiRad's default export) imports identically under the
// Voronoi sampler: adjacent identical apertures merge, so each slice keeps its exact
// aperture, centre angle and MU - the compatibility bar with the midpoint sampler.
TEST(ImportedPlanConverterTest, PairBoundaryPlanImportsIdentically) {
    ImportedPlan imported;
    imported.beams.push_back(pairBoundaryArc());
    const ArcSequenceResult seq = ImportedPlanConverter::toArcSequence(imported, planWith(1000.0, 2));
    expectThreeSlices(seq);
}

TEST(ImportedPlanConverterTest, JawsCloseShieldedPairsAndClipTips) {
    ImportedControlPoint cp = controlPoint(0.0, 0.0, {-6.0, -1.0, 0.0}, {6.0, 2.0, 5.0});
    cp.jawX = {-3.0, 4.0};
    cp.jawY = {-5.0, 8.0};
    const Aperture ap = ImportedPlanConverter::collimatedAperture(cp, {-10.0, 0.0, 10.0, 20.0});
    ASSERT_EQ(ap.bankA.size(), 3u);
    EXPECT_DOUBLE_EQ(ap.bankA[0], -3.0);
    EXPECT_DOUBLE_EQ(ap.bankB[0], 4.0);
    EXPECT_DOUBLE_EQ(ap.bankA[1], -1.0);
    EXPECT_DOUBLE_EQ(ap.bankB[1], 2.0);
    EXPECT_DOUBLE_EQ(ap.bankA[2], ap.bankB[2]);   // above the Y2 jaw: closed
}

TEST(ImportedPlanConverterTest, StaticBeamsBecomeStepAndShootSegments) {
    ImportedBeam beam;
    beam.metersetMU = 60.0;
    beam.couchAngle = -10.0;
    beam.collimatorAngle = 45.0;
    beam.leafBoundaries = {-5.0, 5.0};
    beam.controlPoints = {controlPoint(90.0, 0.0, {-2.0}, {2.0}), controlPoint(90.0, 0.5, {-2.0}, {2.0}),
                          controlPoint(90.0, 0.5, {-1.0}, {1.0}), controlPoint(90.0, 1.0, {-1.0}, {1.0})};
    ImportedPlan imported;
    imported.numFractions = 3;
    imported.prescribedDose = 54.0;
    imported.beams = {beam};

    PlanConfig config;
    ImportedPlanConverter::applyToPlanConfig(imported, config);
    EXPECT_EQ(config.deliveryMode, DeliveryMode::SMLC);
    EXPECT_EQ(config.numFractions, 3);
    EXPECT_EQ(config.gantryAngles, std::vector<double>{90.0});
    EXPECT_EQ(config.couchAngles, std::vector<double>{-10.0});
    EXPECT_EQ(config.collimatorAngles, std::vector<double>{45.0});
    ASSERT_TRUE(config.prescribedDose.has_value());
    EXPECT_DOUBLE_EQ(*config.prescribedDose, 54.0);

    const auto seqs = ImportedPlanConverter::toLeafSequences(imported, planWith(1000.0, 3));
    ASSERT_EQ(seqs.size(), 1u);
    ASSERT_EQ(seqs[0].segments.size(), 2u);   // the leaf move between CPs 1 and 2 delivers nothing
    EXPECT_DOUBLE_EQ(seqs[0].segments[1].bankA[0], -1.0);
    // 60 MU/fx x 3 fx over 100 MU per weight unit (SAD 1000)
    EXPECT_NEAR(seqs[0].totalMU, 60.0 * 3.0 / 100.0, 1e-12);
}

TEST(ImportedPlanConverterTest, IsocenterComesFromConfigThenImportedPlanThenTarget) {
    const Plan plan;   // no patient data: computeIsoCenter() yields the origin
    PlanConfig config;
    auto patient = std::make_shared<PatientData>();

    auto iso = PlanBuilder::resolveIsocenter(config, plan, patient.get());
    EXPECT_EQ(iso, (std::array<double, 3>{0.0, 0.0, 0.0}));

    auto imported = std::make_shared<ImportedPlan>();
    imported->beams.push_back(arcThroughZero());
    patient->setImportedPlan(imported);
    iso = PlanBuilder::resolveIsocenter(config, plan, patient.get());
    EXPECT_EQ(iso, (std::array<double, 3>{1.0, 2.0, 3.0}));

    config.isocenter = std::array<double, 3>{4.0, 5.0, 6.0};
    iso = PlanBuilder::resolveIsocenter(config, plan, patient.get());
    EXPECT_EQ(iso, (std::array<double, 3>{4.0, 5.0, 6.0}));
}

TEST(ImportedPlanConverterTest, ArcPlanMismatchesListWhatKeepsAPlanFromDeliveringTheRtplan) {
    ImportedPlan imported;
    imported.numFractions = 2;
    imported.beams.push_back(arcThroughZero());

    Plan plan = planWith(1000.0, 2);
    EXPECT_FALSE(ImportedPlanConverter::arcPlanMismatches(imported, plan).empty());   // not VMAT
    plan.setDeliveryMode(DeliveryMode::VMAT);
    plan.setVmatSettings(ImportedPlanConverter::toVmatSettings(imported));
    plan.stfProperties().isoCenters = {{1.0, 2.0, 3.0}};
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, plan).empty());

    auto vmat = plan.getVmatSettings();
    vmat.arcs[0].collimatorAngle = 0.0;
    plan.setVmatSettings(vmat);
    plan.setNumOfFractions(3);
    plan.stfProperties().isoCenters = {{1.0, 2.0, 4.0}};
    const auto m = ImportedPlanConverter::arcPlanMismatches(imported, plan);
    ASSERT_EQ(m.size(), 3u);
    EXPECT_NE(m[0].find("collimator"), std::string::npos);
    EXPECT_NE(m[1].find("fraction"), std::string::npos);
    EXPECT_NE(m[2].find("isocenter"), std::string::npos);
}

// The plan's delivery grid is uniform (lround(span / controlPointSpacingDeg) slices), while the
// RTPLAN reconstructs one slice per non-degenerate Voronoi cell. arcPlanMismatches asks whether the
// plan's scalar spacing COULD BE this RTPLAN's — per arc that is the interval of spacings that build
// the reconstructed count — so a spacing that differs from the RTPLAN-derived mean but still builds
// the same number of control points is harmless and must stay silent, while a spacing outside every
// arc's interval cannot have come from this RTPLAN and must be flagged even when every angle agrees.
TEST(ImportedPlanConverterTest, ArcPlanMismatchesFlagsControlPointSpacing) {
    // Non-uniform arc: nine aperture groups over 22 degrees (steps 2,2,2,4,4,4,2,2), so the
    // sampler reconstructs 9 slices and the derived spacing is the mean, 22/9 = 2.444 degrees.
    // A plan grid at 2.0 degrees spans the same arc with lround(22/2) = 11 slices.
    ImportedBeam uneven;
    uneven.name = "Uneven";
    uneven.isArc = true;
    uneven.clockwise = true;
    uneven.metersetMU = 100.0;
    uneven.leafBoundaries = {-10.0, 10.0};
    const double steps[8] = {2.0, 2.0, 2.0, 4.0, 4.0, 4.0, 2.0, 2.0};
    double angle = 0.0;
    for (int k = 0; k < 9; ++k) {
        uneven.controlPoints.push_back(controlPoint(angle, k / 8.0, {-9.0 + k}, {-4.0 + k}));
        if (k < 8) angle += steps[k];
    }
    ImportedPlan imported;
    imported.beams.push_back(uneven);

    const VmatSettings fromRtplan = ImportedPlanConverter::toVmatSettings(imported);
    ASSERT_NEAR(fromRtplan.controlPointSpacingDeg, 22.0 / 9.0, 1e-9);
    ASSERT_EQ(ImportedPlanConverter::toArcSequence(imported, planWith(1000.0, 1)).controlPoints.size(), 9u);

    auto makePlan = [&](double spacing) {
        Plan p = planWith(1000.0, 1);
        p.setDeliveryMode(DeliveryMode::VMAT);
        VmatSettings s = fromRtplan;
        s.controlPointSpacingDeg = spacing;
        p.setVmatSettings(s);
        p.stfProperties().isoCenters = {{0.0, 0.0, 0.0}};
        return p;
    };

    // The plan grid the RTPLAN itself implies: 9 uniform slices of 22/9 degrees, no mismatch.
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, makePlan(22.0 / 9.0)).empty());

    // A 2.0-degree grid: 11 slices where the RTPLAN delivers 9, flagged with the counts.
    const auto m = ImportedPlanConverter::arcPlanMismatches(imported, makePlan(2.0));
    ASSERT_EQ(m.size(), 1u);
    EXPECT_NE(m[0].find("control point spacing"), std::string::npos) << m[0];
    EXPECT_NE(m[0].find("builds 11 control points"), std::string::npos) << m[0];
    EXPECT_NE(m[0].find("reconstructs 9 slices"), std::string::npos) << m[0];
    EXPECT_NE(m[0].find("Apply RTPLAN settings"), std::string::npos) << m[0];

    // A uniform arc at its own spacing stays silent: the grid reproduces the delivered slices.
    ImportedPlan uniform;
    uniform.beams.push_back(pairBoundaryArc());   // three 30-degree slices over 0 -> 90
    const VmatSettings uniformSettings = ImportedPlanConverter::toVmatSettings(uniform);
    ASSERT_NEAR(uniformSettings.controlPointSpacingDeg, 30.0, 1e-9);
    Plan uniformPlan = planWith(1000.0, 1);
    uniformPlan.setDeliveryMode(DeliveryMode::VMAT);
    uniformPlan.setVmatSettings(uniformSettings);
    uniformPlan.stfProperties().isoCenters = {{0.0, 0.0, 0.0}};
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(uniform, uniformPlan).empty());

    // JOHN_DOE-style near-match: a 358-degree arc reconstructed as 180 slices, so the derived
    // spacing is 358/180 = 1.988889 degrees. A plan grid at 1.99 degrees differs from that mean
    // by more than the old 1e-3 absolute tolerance, yet lround(358/1.99) = 180 control points:
    // the same grid, so it must stay silent. A 2.0-degree grid builds lround(358/2) = 179 and
    // IS flagged, with the counts naming the gap.
    ImportedBeam fullArc;
    fullArc.name = "Arc1";
    fullArc.isArc = true;
    fullArc.clockwise = true;   // gantry angles increase: 181 -> 359 -> 1 -> 179
    fullArc.metersetMU = 100.0;
    fullArc.leafBoundaries = {-10.0, 10.0};
    for (int k = 0; k < 180; ++k) {
        double g = 181.0 + 2.0 * k;
        if (g >= 360.0) g -= 360.0;
        fullArc.controlPoints.push_back(controlPoint(g, k / 179.0, {-9.0 + 0.01 * k}, {-4.0 + 0.01 * k}));
    }
    ImportedPlan jd;
    jd.beams.push_back(fullArc);
    const VmatSettings jdSettings = ImportedPlanConverter::toVmatSettings(jd);
    ASSERT_NEAR(jdSettings.controlPointSpacingDeg, 358.0 / 180.0, 1e-9);
    auto jdPlan = [&](double spacing) {
        Plan p = planWith(1000.0, 1);
        p.setDeliveryMode(DeliveryMode::VMAT);
        VmatSettings s = jdSettings;
        s.controlPointSpacingDeg = spacing;
        p.setVmatSettings(s);
        p.stfProperties().isoCenters = {{0.0, 0.0, 0.0}};
        return p;
    };
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(jd, jdPlan(1.99)).empty());
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(jd, jdPlan(358.0 / 180.0)).empty());
    const auto mj = ImportedPlanConverter::arcPlanMismatches(jd, jdPlan(2.0));
    ASSERT_EQ(mj.size(), 1u);
    EXPECT_NE(mj[0].find("builds 179 control points"), std::string::npos) << mj[0];
    EXPECT_NE(mj[0].find("reconstructs 180 slices"), std::string::npos) << mj[0];

    // Gating: when the arc sets themselves differ, only the arc-count message is reported — no
    // spacing comparison built on arcs that never lined up.
    ImportedPlan twoArcs;
    twoArcs.beams.push_back(fullArc);
    twoArcs.beams.push_back(fullArc);
    Plan oneArc = jdPlan(5.0);   // spacing that would flag a single arc if the check ran
    const auto mg = ImportedPlanConverter::arcPlanMismatches(twoArcs, oneArc);
    ASSERT_EQ(mg.size(), 1u) << mg[0];
    EXPECT_NE(mg[0].find("arc(s)"), std::string::npos) << mg[0];
}

namespace {

/// Builds an arc beam from (gantry angle, cumulative weight, bankA, bankB) tuples.
ImportedBeam beamFromCps(const std::string& name, bool clockwise, double metersetMU,
                        const std::vector<std::array<double, 4>>& cps) {
    ImportedBeam beam;
    beam.name = name;
    beam.isArc = true;
    beam.clockwise = clockwise;
    beam.metersetMU = metersetMU;
    beam.leafBoundaries = {-10.0, 10.0};
    for (const auto& v : cps)
        beam.controlPoints.push_back(controlPoint(v[0], v[1], {v[2]}, {v[3]}));
    return beam;
}

/// Sum of the MU of the slices belonging to arc `arc`.
double arcMU(const ArcSequenceResult& seq, size_t arc) {
    double mu = 0.0;
    for (const auto& cp : seq.controlPoints)
        if (cp.geometry.arcIndex == arc) mu += cp.mu;
    return mu;
}

} // namespace

// FIX 2: MU delivered during a gantry hold belongs to the LAST SLICE OF ITS OWN ARC. Here the
// first arc ends with two control points parked at 60 degrees, so the tail weight has no slice of
// its own; it must land on the first arc's final slice.
TEST(ImportedPlanConverterTest, TrailingGantryHoldCreditsItsOwnArc) {
    ImportedPlan imported;
    // Arc 0: cells 20/20/20 degrees on 0 -> 60, plus a zero-width group parked at 60 that carries
    // the last 0.1 of the weight (the group owning the 40 -> 60 cell is itself parked there).
    imported.beams.push_back(beamFromCps("HoldArc", true, 100.0,
                                         {{0.0, 0.0, -8.0, -4.0}, {20.0, 0.3, -6.0, -2.0},
                                          {40.0, 0.6, -4.0, 0.0}, {60.0, 0.9, -2.0, 2.0},
                                          {60.0, 1.0, 0.0, 4.0}}));
    // Arc 1: a plain arc on 180 -> 240, cells 15/30/15.
    imported.beams.push_back(beamFromCps("PlainArc", true, 100.0,
                                         {{180.0, 0.0, -3.0, 3.0}, {210.0, 0.5, -2.0, 4.0},
                                          {240.0, 1.0, -1.0, 5.0}}));

    const ArcSequenceResult seq = ImportedPlanConverter::toArcSequence(imported, planWith(1000.0, 2));
    ASSERT_EQ(seq.controlPoints.size(), 7u);
    for (const auto& cp : seq.controlPoints) EXPECT_GT(cp.geometry.width, 0.0);

    // 100 machine MU per fraction at 50 MU per weight unit: each full arc is 2.0 weight units.
    EXPECT_NEAR(arcMU(seq, 0), 2.0, 1e-9);
    EXPECT_NEAR(arcMU(seq, 1), 2.0, 1e-9);
    EXPECT_NEAR(seq.totalMU, 4.0, 1e-9);

    // Arc 0 tiles 0 -> 60 as 10/20/20/10 degrees and arc 1 as 15/30/15; the parked group's 0.2
    // units land on arc 0's own final slice (0.6 of its own + 0.2 held), never on arc 1.
    const auto& arc0Last = seq.controlPoints[3];
    EXPECT_EQ(arc0Last.geometry.arcIndex, 0u);
    EXPECT_NEAR(arc0Last.mu, 0.8, 1e-9);
    EXPECT_NEAR(arc0Last.aperture.weight, arc0Last.mu, 1e-12);
    EXPECT_NEAR(seq.controlPoints[2].mu, 0.6, 1e-9);
    EXPECT_EQ(seq.controlPoints[4].geometry.arcIndex, 1u);
    EXPECT_NEAR(seq.controlPoints[4].mu, 0.0, 1e-12);   // arc 1's own first cell carries weight 0
    EXPECT_NEAR(seq.controlPoints[5].mu, 1.0, 1e-9);
}

// FIX 2, the case that actually mis-credited a neighbour: an arc whose groups are ALL zero-width
// emits no slice, so result.controlPoints.back() is the PREVIOUS arc's last slice. Its MU must not
// be paid to another beam; it is left out of the sequence and reported by a warning.
TEST(ImportedPlanConverterTest, ArcWithNoSliceDoesNotChargeThePreviousArc) {
    ImportedPlan imported;
    imported.beams.push_back(beamFromCps("GoodArc", true, 100.0,
                                         {{0.0, 0.0, -8.0, 8.0}, {20.0, 1.0 / 3.0, -7.0, 8.0},
                                          {40.0, 2.0 / 3.0, -6.0, 8.0}, {60.0, 1.0, -5.0, 8.0}}));
    // Every control point parked at 180 with a distinct aperture: two groups, both zero-width.
    imported.beams.push_back(beamFromCps("ParkedArc", true, 100.0,
                                         {{180.0, 0.0, -5.0, 5.0}, {180.0, 1.0, 1.0, 5.0}}));

    const ArcSequenceResult seq = ImportedPlanConverter::toArcSequence(imported, planWith(1000.0, 2));
    ASSERT_EQ(seq.controlPoints.size(), 4u);                 // only the first arc's slices
    for (const auto& cp : seq.controlPoints) EXPECT_EQ(cp.geometry.arcIndex, 0u);
    // The parked arc's 2.0 weight units are NOT charged to arc 0's final slice.
    EXPECT_NEAR(arcMU(seq, 0), 2.0, 1e-9);
    EXPECT_NEAR(seq.totalMU, 2.0, 1e-9);
}

// FIX 3: the control point spacing is total gantry travel divided by the number of slices the
// Voronoi sampler reconstructs, so it agrees with the tiling by construction. The median of the
// moving intervals (and the mean before it) mis-stated the 2-slice centre-angle arc.
TEST(ImportedPlanConverterTest, SpacingIsTravelPerReconstructedSlice) {
    const Plan plan = planWith(1000.0, 2);

    // (a) Pair-boundary layout, three 30-degree slices: the zero-travel boundary pairs add no
    // travel, so the value is the slice spacing - the R6 regression bar.
    ImportedPlan pairPlan;
    pairPlan.beams.push_back(pairBoundaryArc());
    EXPECT_NEAR(ImportedPlanConverter::toVmatSettings(pairPlan).controlPointSpacingDeg, 30.0, 1e-9);

    // (b) Centre-angle layout: the half-width steps at the arc ends are the first and last slices
    // of the same travel, whatever the slice count.
    ImportedPlan centrePlan;
    centrePlan.beams.push_back(centreAngleArc());
    EXPECT_NEAR(ImportedPlanConverter::toVmatSettings(centrePlan).controlPointSpacingDeg, 30.0, 1e-9);

    ImportedPlan twoSlice;
    {
        // N = 2 on 0 -> 90: CPs at 0, 22.5, 67.5, 90 with the apertures held across each slice.
        ImportedBeam beam;
        beam.name = "Two";
        beam.isArc = true;
        beam.clockwise = true;
        beam.metersetMU = 100.0;
        beam.leafBoundaries = {-10.0, 10.0};
        const double angles[4] = {0.0, 22.5, 67.5, 90.0};
        const double weights[4] = {0.0, 0.5, 1.0, 1.0};
        for (int k = 0; k < 4; ++k)
            beam.controlPoints.push_back(controlPoint(angles[k], weights[k],
                                                      {k < 2 ? -8.0 : -3.0}, {k < 2 ? -2.0 : 7.0}));
        twoSlice.beams.push_back(beam);
    }
    EXPECT_NEAR(ImportedPlanConverter::toVmatSettings(twoSlice).controlPointSpacingDeg, 45.0, 1e-9);
    // The reconstruction agrees: two 45-degree slices.
    const ArcSequenceResult twoSeq = ImportedPlanConverter::toArcSequence(twoSlice, plan);
    ASSERT_EQ(twoSeq.controlPoints.size(), 2u);
    EXPECT_NEAR(twoSeq.controlPoints[0].geometry.width, 45.0, 1e-9);
    EXPECT_NEAR(twoSeq.controlPoints[1].geometry.width, 45.0, 1e-9);

    ImportedPlan thirtySix;
    {
        // N = 36 on 0 -> 180 (5-degree slices), centre-angle layout.
        ImportedBeam beam;
        beam.name = "ThirtySix";
        beam.isArc = true;
        beam.clockwise = true;
        beam.metersetMU = 100.0;
        beam.leafBoundaries = {-10.0, 10.0};
        const int n = 36;
        beam.controlPoints.push_back(controlPoint(0.0, 0.0, {-9.0}, {-4.0}));
        for (int k = 0; k < n; ++k)
            beam.controlPoints.push_back(controlPoint(2.5 + 5.0 * k, (k + 1.0) / n,
                                                      {-9.0 + 0.2 * k}, {-4.0 + 0.2 * k}));
        beam.controlPoints.push_back(controlPoint(180.0, 1.0, {-9.0 + 0.2 * (n - 1)}, {-4.0 + 0.2 * (n - 1)}));
        thirtySix.beams.push_back(beam);
    }
    EXPECT_NEAR(ImportedPlanConverter::toVmatSettings(thirtySix).controlPointSpacingDeg, 5.0, 1e-9);
    const ArcSequenceResult bigSeq = ImportedPlanConverter::toArcSequence(thirtySix, plan);
    ASSERT_EQ(bigSeq.controlPoints.size(), 36u);
    for (const auto& cp : bigSeq.controlPoints) EXPECT_NEAR(cp.geometry.width, 5.0, 1e-9);

    // (c) Non-uniform arc: consecutive steps 2,2,2,4,4,4,2,2 over nine distinct apertures. The
    // reported spacing is the MEAN slice width, 22/9, not a per-slice guarantee.
    ImportedPlan uneven;
    {
        ImportedBeam beam;
        beam.name = "Uneven";
        beam.isArc = true;
        beam.clockwise = true;
        beam.metersetMU = 100.0;
        beam.leafBoundaries = {-10.0, 10.0};
        const double steps[8] = {2.0, 2.0, 2.0, 4.0, 4.0, 4.0, 2.0, 2.0};
        double angle = 0.0;
        for (int k = 0; k < 9; ++k) {
            beam.controlPoints.push_back(controlPoint(angle, k / 8.0, {-9.0 + k}, {-4.0 + k}));
            if (k < 8) angle += steps[k];
        }
        uneven.beams.push_back(beam);
    }
    EXPECT_NEAR(ImportedPlanConverter::toVmatSettings(uneven).controlPointSpacingDeg, 22.0 / 9.0, 1e-9);
    const ArcSequenceResult unevenSeq = ImportedPlanConverter::toArcSequence(uneven, plan);
    ASSERT_EQ(unevenSeq.controlPoints.size(), 9u);
    double widthSum = 0.0;
    for (const auto& cp : unevenSeq.controlPoints) widthSum += cp.geometry.width;
    EXPECT_NEAR(widthSum / 9.0, 22.0 / 9.0, 1e-9);   // the mean, and the slices are not all equal
    bool allEqual = true;
    for (const auto& cp : unevenSeq.controlPoints)
        allEqual &= std::abs(cp.geometry.width - 22.0 / 9.0) < 1e-6;
    EXPECT_FALSE(allEqual);
}

// Pins the aperture-run merge as it behaves today (see the ImportedPlanConverter comment): the
// merge keys on the aperture ALONE, which is what lets the pair-boundary layout reconstruct. Two
// adjacent slices with identical apertures at DIFFERENT angles are therefore indistinguishable
// from one slice whose aperture is held, and collapse into a single wider slice. The gate on
// gantry angle that would keep them apart was tried and breaks both export layouts (it doubles
// the pair-boundary control point count and loses the centre-angle arc ends), so the collapse is
// the documented behaviour rather than a bug to fix here.
TEST(ImportedPlanConverterTest, IdenticalAperturesAtDifferentAnglesCollapseByDesign) {
    ImportedBeam beam;
    beam.name = "FullOpen";
    beam.isArc = true;
    beam.clockwise = true;
    beam.metersetMU = 100.0;
    beam.leafBoundaries = {-10.0, 10.0};
    // A jaw-limited / full-open arc: the same aperture at three slice centres.
    for (const auto& [angle, w] : std::vector<std::pair<double, double>>{{0.0, 0.0}, {30.0, 1.0 / 3.0},
                                                                         {60.0, 2.0 / 3.0}, {90.0, 1.0}}) {
        ImportedControlPoint cp;
        cp.gantryAngle = angle;
        cp.cumulativeWeight = w;
        cp.bankA = {-20.0};
        cp.bankB = {20.0};
        beam.controlPoints.push_back(cp);
    }
    ImportedPlan imported;
    imported.beams.push_back(beam);

    const ArcSequenceResult seq = ImportedPlanConverter::toArcSequence(imported, planWith(1000.0, 2));
    ASSERT_EQ(seq.controlPoints.size(), 1u);              // one 90-degree slice, not three
    EXPECT_NEAR(seq.controlPoints[0].geometry.width, 90.0, 1e-9);
    EXPECT_NEAR(seq.totalMU, 2.0, 1e-9);                  // aperture x MU is preserved
}

namespace {

/// A VMAT plan carrying `settings` with its OWN control point spacing and an isocenter at the
/// origin (the imported fixtures leave their beams' isocenter at the default, so the isocenter
/// check stays silent and only the grid is under test).
Plan planAtSpacing(const VmatSettings& settings, double spacing) {
    Plan p = planWith(1000.0, 1);
    p.setDeliveryMode(DeliveryMode::VMAT);
    VmatSettings s = settings;
    s.controlPointSpacingDeg = spacing;
    p.setVmatSettings(s);
    p.stfProperties().isoCenters = {{0.0, 0.0, 0.0}};
    return p;
}

/// Uniform PAIR-BOUNDARY arc: `count` slices of `step` degrees from gantry 0, a distinct aperture
/// per slice, so the Voronoi sampler reconstructs exactly `count` non-degenerate slices whose mean
/// width is `step` and whose arc span is `count * step`.
ImportedBeam uniformArc(const std::string& name, double step, int count) {
    ImportedBeam beam;
    beam.name = name;
    beam.isArc = true;
    beam.clockwise = true;
    beam.metersetMU = 100.0;
    beam.leafBoundaries = {-10.0, 10.0};
    for (int k = 0; k < count; ++k) {
        const double w0 = k / static_cast<double>(count);
        const double w1 = (k + 1) / static_cast<double>(count);
        beam.controlPoints.push_back(controlPoint(step * k, w0, {-9.0 + 0.1 * k}, {9.0 - 0.1 * k}));
        beam.controlPoints.push_back(controlPoint(step * (k + 1), w1, {-9.0 + 0.1 * k}, {9.0 - 0.1 * k}));
    }
    return beam;
}

} // namespace

// FIX A: the grid check asks whether the plan's single scalar spacing COULD BE this RTPLAN's, not
// whether it reproduces every arc's count. Per arc the spacings that build its reconstructed count
// n over its span s form (s / (n + 0.5), s / (n - 0.5)]; the right end is CLOSED because
// std::lround breaks halves away from zero, so s / p == n - 0.5 still builds n.
TEST(ImportedPlanConverterTest, SpacingIntervalMembershipDecidesTheGridCheck) {
    ImportedPlan imported;
    imported.beams.push_back(uniformArc("Arc", 30.0, 3));   // span 90, 3 slices, mean 30
    const VmatSettings fromRtplan = ImportedPlanConverter::toVmatSettings(imported);
    ASSERT_NEAR(fromRtplan.controlPointSpacingDeg, 30.0, 1e-9);
    ASSERT_EQ(ImportedPlanConverter::toArcSequence(imported, planWith(1000.0, 1)).controlPoints.size(), 3u);

    // The interval is (90 / 3.5, 90 / 2.5] = (25.714, 36.0].
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 30.0)).empty());
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 36.0)).empty())
        << "lround(90 / 36) = lround(2.5) = 3: the closed right end still builds the 3 delivered slices";
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 26.0)).empty());
    // The interval is (90 / 3.5, 90 / 2.5] = (25.714, 36.0]. It is wider than the mean itself: 32
    // deg and 28 deg are not this RTPLAN's slice width, yet both build lround(90 / p) = 3 control
    // points, so they describe the delivered grid and stay silent.
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 32.0)).empty());
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 28.0)).empty());

    // Outside the interval: the plan's grid cannot be this RTPLAN's spacing.
    const auto coarse = ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 37.0));
    ASSERT_EQ(coarse.size(), 1u) << (coarse.empty() ? std::string() : coarse[0]);
    EXPECT_NE(coarse[0].find("builds 2 control points"), std::string::npos) << coarse[0];
    EXPECT_NE(coarse[0].find("reconstructs 3 slices"), std::string::npos) << coarse[0];
    const auto fine = ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 25.0));
    ASSERT_EQ(fine.size(), 1u) << (fine.empty() ? std::string() : fine[0]);
    EXPECT_NE(fine[0].find("builds 4 control points"), std::string::npos) << fine[0];
    // A single arc always admits one value satisfying every arc (itself), so the advice may name
    // it: the RTPLAN's own mean, which the plan does not use here.
    EXPECT_NE(fine[0].find("set the control point spacing to 30.000000 deg"), std::string::npos) << fine[0];
}

// FIX A, the n == 1 case: the plan's grid never holds FEWER than one control point, so every
// spacing coarser than span / 1.5 reproduces a single-slice arc. The naive ceiling
// span / (n - 0.5) = 2 * span would reject plans that are perfectly consistent with the RTPLAN.
TEST(ImportedPlanConverterTest, SingleSliceArcHasNoUpperSpacingBound) {
    ImportedBeam held;
    held.name = "Held";
    held.isArc = true;
    held.clockwise = true;
    held.metersetMU = 100.0;
    held.leafBoundaries = {-10.0, 10.0};
    // One aperture held across the whole arc: the two control points share it and merge into a
    // single group owning 0 -> 90 degrees.
    held.controlPoints.push_back(controlPoint(0.0, 0.0, {-9.0}, {9.0}));
    held.controlPoints.push_back(controlPoint(90.0, 1.0, {-9.0}, {9.0}));
    ImportedPlan imported;
    imported.beams.push_back(held);

    const VmatSettings fromRtplan = ImportedPlanConverter::toVmatSettings(imported);
    ASSERT_NEAR(fromRtplan.controlPointSpacingDeg, 90.0, 1e-9);
    ASSERT_EQ(ImportedPlanConverter::toArcSequence(imported, planWith(1000.0, 1)).controlPoints.size(), 1u);

    // Interval (90 / 1.5, infinity) = (60, infinity): coarser plans clamp to one control point.
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 90.0)).empty());
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 200.0)).empty())
        << "lround(90 / 200) = 0, clamped to the single control point the arc has";
    const auto fine = ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(fromRtplan, 50.0));
    ASSERT_EQ(fine.size(), 1u) << (fine.empty() ? std::string() : fine[0]);
    EXPECT_NE(fine[0].find("builds 2 control points"), std::string::npos) << fine[0];
}

// FIX A + FIX B: with heterogeneous arcs, `toVmatSettings` stores the FINEST arc's mean, so the
// scalar CANNOT describe every arc. A spacing that is one arc's own mean must then warn about the
// other arcs, never hard-stop: `toArcSequence` delivers the RTPLAN's own slices whatever the plan's
// uniform grid holds, so the settings disagree while the dose stays correct.
TEST(ImportedPlanConverterTest, HeterogeneousArcsWarnInsteadOfFailing) {
    // Case 1: a 358-degree arc of 180 slices (mean 1.988889) beside a 180-degree arc of 90 slices
    // (mean exactly 2.0). The plan stores the min, 1.988889, which builds lround(180 / 1.988889) =
    // 91 slices over the second arc instead of its 90.
    ImportedPlan coarse;
    coarse.beams.push_back(uniformArc("Fine", 358.0 / 180.0, 180));
    coarse.beams.push_back(uniformArc("Coarse", 2.0, 90));
    const VmatSettings coarseSettings = ImportedPlanConverter::toVmatSettings(coarse);
    ASSERT_NEAR(coarseSettings.controlPointSpacingDeg, 358.0 / 180.0, 1e-9);

    testing::internal::CaptureStdout();
    const auto m1 = ImportedPlanConverter::arcPlanMismatches(coarse, planAtSpacing(coarseSettings, 358.0 / 180.0));
    const std::string out1 = testing::internal::GetCapturedStdout();
    EXPECT_TRUE(m1.empty()) << "the plan was derived from this RTPLAN: " << (m1.empty() ? std::string() : m1[0]);
    EXPECT_NE(out1.find("[WARN]"), std::string::npos) << out1;
    EXPECT_NE(out1.find("arc 2"), std::string::npos) << out1;
    EXPECT_NE(out1.find("differing control point spacing"), std::string::npos) << out1;
    // The delivered sequence is still the RTPLAN's own slices, not the plan's 91-point grid.
    EXPECT_EQ(ImportedPlanConverter::toArcSequence(coarse, planAtSpacing(coarseSettings, 358.0 / 180.0))
                  .controlPoints.size(), 270u);

    // Case 2: a 358-degree arc of 180 slices beside a 90-degree arc of 46 slices (mean
    // 1.956522). NO scalar satisfies both arcs, so this plan could previously never pass.
    ImportedPlan disjoint;
    disjoint.beams.push_back(uniformArc("Fine", 358.0 / 180.0, 180));
    disjoint.beams.push_back(uniformArc("Coarse", 90.0 / 46.0, 46));
    const VmatSettings disjointSettings = ImportedPlanConverter::toVmatSettings(disjoint);
    ASSERT_NEAR(disjointSettings.controlPointSpacingDeg, 90.0 / 46.0, 1e-9);

    testing::internal::CaptureStdout();
    const auto m2 = ImportedPlanConverter::arcPlanMismatches(disjoint, planAtSpacing(disjointSettings, 90.0 / 46.0));
    const std::string out2 = testing::internal::GetCapturedStdout();
    EXPECT_TRUE(m2.empty()) << "the plan was derived from this RTPLAN: " << (m2.empty() ? std::string() : m2[0]);
    EXPECT_NE(out2.find("[WARN]"), std::string::npos) << out2;
    EXPECT_NE(out2.find("arc 1"), std::string::npos) << out2;
}

// FIX A: when the plan's spacing is outside EVERY arc's interval, the plan was not derived from
// this RTPLAN at all and the hard stop stands. With disjoint per-arc intervals the message must
// not name a value — the plan has one scalar, and either arc's mean would break the other.
TEST(ImportedPlanConverterTest, SpacingOutsideEveryArcIntervalStillFails) {
    ImportedPlan disjoint;
    disjoint.beams.push_back(uniformArc("Fine", 358.0 / 180.0, 180));   // (1.98338, 1.99443]
    disjoint.beams.push_back(uniformArc("Coarse", 90.0 / 46.0, 46));    // (1.93548, 1.97802]
    const VmatSettings settings = ImportedPlanConverter::toVmatSettings(disjoint);

    testing::internal::CaptureStdout();
    const auto m = ImportedPlanConverter::arcPlanMismatches(disjoint, planAtSpacing(settings, 2.0));
    const std::string out = testing::internal::GetCapturedStdout();
    ASSERT_EQ(m.size(), 2u) << (m.empty() ? out : m[0]);
    EXPECT_NE(m[0].find("arc 1"), std::string::npos) << m[0];
    EXPECT_NE(m[1].find("arc 2"), std::string::npos) << m[1];
    for (const auto& s : m) {
        EXPECT_NE(s.find("Apply RTPLAN settings"), std::string::npos) << s;
        EXPECT_NE(s.find("no single value"), std::string::npos) << s;
        EXPECT_EQ(s.find("set the control point spacing to"), std::string::npos)
            << "naming one arc's mean would break the other: " << s;
    }
    EXPECT_EQ(out.find("[WARN]"), std::string::npos) << out;   // a hard stop, not a warning
}

// FIX A: an arc whose geometry already differs from the plan's has no grid to compare — the plan
// would build its control points over the PLAN's span, so a count message on top of the geometry
// one only restates the same disagreement.
TEST(ImportedPlanConverterTest, GeometryMismatchSuppressesTheGridMessage) {
    ImportedPlan imported;
    imported.beams.push_back(uniformArc("Arc", 30.0, 3));   // span 90, 3 slices
    const VmatSettings fromRtplan = ImportedPlanConverter::toVmatSettings(imported);

    // The plan's arc runs to 180 instead of 90: at a 2.0 deg spacing its grid would build 90
    // control points where the RTPLAN reconstructs 3, but that gap is the span difference.
    VmatSettings wider = fromRtplan;
    wider.arcs[0].stopAngle = 180.0;
    const auto m = ImportedPlanConverter::arcPlanMismatches(imported, planAtSpacing(wider, 2.0));
    ASSERT_EQ(m.size(), 1u) << (m.empty() ? std::string() : m[0]);
    EXPECT_NE(m[0].find("gantry range or direction"), std::string::npos) << m[0];
    EXPECT_EQ(m[0].find("control point spacing"), std::string::npos) << m[0];
}

} // namespace optirad::tests
