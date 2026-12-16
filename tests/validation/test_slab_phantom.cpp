#include <gtest/gtest.h>
#include "validation/SlabPhantom.hpp"
#include "core/PatientData.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>

namespace optirad::tests {

namespace {

// ---------------------------------------------------------------------------
// Reference data — read this before changing anything below.
//
// A slab heterogeneity benchmark needs an independent reference (Monte Carlo or measurement) to be
// a validation. None is available to this repository offline. Published photon-beam Monte-Carlo
// benchmark data exists, but the tabulated slab depth-dose arrays sit behind paywalls and are not
// redistributable into this repository, and nothing equivalent was reachable from here.
//
// Deliberately NO specific paper is cited as the source of that data. An earlier revision of this
// file cited two; both were wrong (one had the wrong journal and locator, the other did not resolve
// at all), and they were the stated evidence for the decision to substitute a weaker reference. A
// fabricated citation supporting a true conclusion is still a fabricated citation, which is the
// exact failure mode this item exists to prevent. The claim above is about what this repository
// could obtain, and needs no locator to stand. If real reference data is ever added, cite it here
// with the locator verified against the publisher, not against a search snippet.
//
// Fabricating "MC reference" numbers would be worse than having none, so this file does NOT compare
// against reality. What it compares against is the homogeneous-water curve of the same geometry.
// The OptiRad type-1 pencil beam scores dose as a function of radiological (water-equivalent) depth
// only, so the water curve evaluated at the slab's WEL depth is an exact fixed point of the model.
//
// WHAT THE NUMBERS MEAN — read before quoting any of them.
//
// For a laterally uniform slab the model's central-axis dose separates exactly:
//     dose(d) = f(WEL(d)) * g(d),   g(d) = ((SAD)/(SAD + d))^2 * ...   (PencilBeamEngine::buildFluenceModel)
// because at a fixed geometric depth every voxel shares the same inverse-square factor and the same
// lateral kernel coordinates, and only the radiological depth differs from water. Two consequences:
//
//   * `maxRatioDeviation` is NOT a physics error. slab(d)/water(WEL) = g(d)/g(WEL), which is pure
//     geometry: at d = 130 mm, WEL = 95 mm, SSD = 900 mm it is ((SSD+WEL)/(SSD+d))^2 - 1 = 6.681 %,
//     and the measured value is 6.68065 %. Quote it as an inverse-square bookkeeping factor.
//   * `maxScatterFreeDeviation` is an IDENTITY, not a measurement. Dividing out g leaves
//     f(WEL)/f(WEL) == 1 for ANY depth-only model on ANY laterally uniform slab. The residual
//     ~7e-7 is the float32 noise floor of VoxelRecord::d[] (epsilon = 1.19e-7), not a measurement
//     of interface physics. It is retained as a TRIPWIRE (a collapsed-cone engine would break it,
//     and precision or interpolation changes can only shrink it), not as evidence.
//
// THE ACTUAL FINDING is the gap between the fitted rigid shift and the WEL shift: -23.2 mm against
// -35 mm for lung, +13.45 mm against +20 mm for bone, with fit residuals of 0.33 % and 0.15 %. That
// gap is non-analytic and genuinely engine-dependent: it says the model's WEL handling and its
// inverse-square handling are mutually INCONSISTENT — the depth scaling it applies to attenuation
// does not agree with the depth scaling it applies to divergence. Promote that number, not the 1e-7.
//
// The laterally inhomogeneous case is ALSO an identity, and an earlier revision of this header called
// it a measurement. With a lung column occupying only part of the beam, dose(v) = SUM_b K(v,b)*d_v
// has the SAME K and fluence in both phantoms (same surface ED, hence same mean SSD and same kernel
// index; fx/fz are pure geometry), and d_v is constant over b, so the kernel sum cancels and
// ratio = f(WEL(v))/f(WEL_water(v)). Off-column the WEL is equal by construction.
//
// The proof is `LateralWelNeutralColumnIsInvisible`: a lung-then-bone column whose water-equivalent
// depth is EXACTLY water's gives in-column max|ratio-1| = 0.00000000000e+00 at 150/200/250 mm, and
// lung-then-bone is bit-identical to bone-then-lung. Inside the column, where two real interfaces sit
// in the path, the model still cannot see anything. It is WEL-only and ORDER-BLIND.
//
// That makes `LateralWelNeutralColumnIsInvisible` the sharpest heterogeneity TRIPWIRE here. It is the
// same identity — equal WEL forces ratio 1 for any depth-only model — but it is measured INSIDE a
// column containing two real density interfaces, so WEL bookkeeping is the only thing holding the
// answer at 1: an engine with interface physics or order-dependent transport breaks it while its WEL
// arithmetic stays correct. The off-column and scatter-free bounds only fire on lateral leakage or
// kernel-selection drift, which is much less.
//
// Consequently the interface tests below are CHARACTERISATION, not gating against truth. Their job
// is to (a) pin the harness maths exactly, (b) record the current deviation as a regression
// baseline so the engine cannot silently get worse, and (c) be tightened deliberately — with real
// reference data and physics sign-off — when a collapsed-cone engine (item R5) lands. The
// tolerances are the measured values plus headroom, not a passing grade.
// ---------------------------------------------------------------------------

// Reduced geometry for the interface cases: 100 mm square field, SSD 90 cm, 2.5 mm dose grid,
// 150 mm lateral half-size and 300 mm deep. The volume is cubic (120^3), which keeps the CT,
// structure and dose-grid index conventions interchangeable for the symmetric phantom used here.
// Each compute() is ~1 s, so the suite stays cheap.
SlabPhantomConfig slabConfig(std::vector<SlabLayer> layers) {
    SlabPhantomConfig c;
    c.resolutionMm = 2.5;
    c.fieldSizeMm = 100.0;
    c.bixelWidthMm = 5.0;
    c.isocenterDepthMm = 100.0;
    c.lateralHalfSizeMm = 150.0;
    c.depthMm = 300.0;
    c.fluencePixelMm = 1.5;
    c.layers = std::move(layers);
    return c;
}

constexpr double kNormalizeDepthMm = 30.0;   // upstream of the 75 mm interface
constexpr double kSlabTopMm = 75.0;
constexpr double kSlabBottomMm = 125.0;

struct SlabRuns {
    SlabPhantomResult water;
    SlabPhantomResult lung;
    SlabPhantomResult bone;
    SlabPhantomResult lungColumn;
    SlabPhantomResult welNeutral;
    SlabPhantomResult welNeutralReversed;
    SlabComparison lungVsWater;
    SlabComparison boneVsWater;
};

// Lateral extent of the off-axis lung column used by the lateral-inhomogeneity case. The boundary
// is deliberately kept strictly inside the 100 mm field (edges at +-50 mm at the surface) so the
// column edge and the field edge cannot be confused.
constexpr double kColumnXMinMm = 0.0;
constexpr double kColumnXMaxMm = 30.0;
// WEL-neutral column: 20 mm lung + 35 mm bone = 55 mm of path, spanning the same 75-130 mm depth
// band as the other slabs. Both interfaces land on the 2.5 mm dose grid.
constexpr double kWelNeutralStackMm = 55.0;

SlabRuns* g_runs = nullptr;

class SlabBenchmark : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
#ifdef OPTIRAD_HAS_CUDA
        // The harness runs the production matrix-free pipeline, which requires CUDA.
        SlabRuns r;
        r.water = SlabPhantom::compute(slabConfig({}));
        // 50 mm slab centred on the isocenter: water to 75 mm, slab 75-125 mm, distal water.
        r.lung = SlabPhantom::compute(slabConfig({{kSlabTopMm, SlabPhantom::kHuWater},
                                                  {kSlabBottomMm - kSlabTopMm, SlabPhantom::kHuLung},
                                                  {300.0 - kSlabBottomMm, SlabPhantom::kHuWater}}));
        r.bone = SlabPhantom::compute(slabConfig({{kSlabTopMm, SlabPhantom::kHuWater},
                                                  {kSlabBottomMm - kSlabTopMm, SlabPhantom::kHuBone},
                                                  {300.0 - kSlabBottomMm, SlabPhantom::kHuWater}}));
        // Laterally INHOMOGENEOUS case: the same 50 mm lung slab, but only over x in [0, 30) mm.
        // Everything outside that column is water at every depth, so a voxel at x well clear of the
        // column sees a path that is identical to the homogeneous-water phantom. Unlike the
        // laterally uniform slab, this geometry is NOT one on which the model's answer can be
        // derived analytically, so the comparison below is a measurement rather than an identity.
        r.lungColumn = SlabPhantom::compute(slabConfig({{kSlabTopMm, SlabPhantom::kHuWater},
                                                        {kSlabBottomMm - kSlabTopMm, SlabPhantom::kHuLung,
                                                         kColumnXMinMm, kColumnXMaxMm},
                                                        {300.0 - kSlabBottomMm, SlabPhantom::kHuWater}}));
        // WEL-NEUTRAL column: 20 mm lung (RED 0.300 -> 6.0 mm WEL) + 35 mm bone (RED 1.400 ->
        // 49.0 mm WEL) over a 55 mm path that water also counts as 55.0 mm. The column's
        // radiological depth is EXACTLY water's, with both boundaries on the 2.5 mm grid so
        // quantisation cannot hide a difference. Any density response whatsoever - interface
        // build-up, lateral fluence imbalance, order-dependent transport - must show up here as a
        // ratio different from 1. The reversed stack has the same WEL in the opposite order, which a
        // transport engine cannot produce identically.
        r.welNeutral = SlabPhantom::compute(slabConfig({
            {kSlabTopMm, SlabPhantom::kHuWater},
            {20.0, SlabPhantom::kHuLung, kColumnXMinMm, kColumnXMaxMm},
            {35.0, SlabPhantom::kHuBone, kColumnXMinMm, kColumnXMaxMm},
            {300.0 - kSlabTopMm - kWelNeutralStackMm, SlabPhantom::kHuWater}}));
        r.welNeutralReversed = SlabPhantom::compute(slabConfig({
            {kSlabTopMm, SlabPhantom::kHuWater},
            {35.0, SlabPhantom::kHuBone, kColumnXMinMm, kColumnXMaxMm},
            {20.0, SlabPhantom::kHuLung, kColumnXMinMm, kColumnXMaxMm},
            {300.0 - kSlabTopMm - kWelNeutralStackMm, SlabPhantom::kHuWater}}));
        r.lungVsWater = compareSlabAgainstWater(r.lung, r.water, kNormalizeDepthMm);
        r.boneVsWater = compareSlabAgainstWater(r.bone, r.water, kNormalizeDepthMm);
        g_runs = new SlabRuns(std::move(r));
#endif
    }
    static void TearDownTestSuite() { delete g_runs; g_runs = nullptr; }
};

/// Central-axis dose at `depthMm` below the surface, normalised to the curve's own value at
/// `kNormalizeDepthMm` (upstream of any interface).
double pddAt(const SlabPhantomResult& r, double depthMm) {
    const auto& c = r.centralAxis;
    auto at = [&](double d) {
        const double y = r.surfaceY + d;
        size_t idx = 0;
        double best = std::numeric_limits<double>::max();
        for (size_t i = 0; i < c.position.size(); ++i) {
            const double e = std::abs(c.position[i] - y);
            if (e < best) { best = e; idx = i; }
        }
        return c.dose[idx];
    };
    const double ref = at(kNormalizeDepthMm);
    return ref > 0.0 ? at(depthMm) / ref : 0.0;
}

void printComparison(const char* name, const SlabComparison& c) {
    std::cout << name << ": fit " << c.fitDepthMinMm << "-" << c.fitDepthMaxMm << " mm, WEL shift "
              << c.expectedWelShiftMm << " mm, best rigid shift " << c.bestShiftMm
              << " mm, fit residual " << (100.0 * c.fitResidualFraction) << " %, max |ratio-1| "
              << (100.0 * c.maxRatioDeviation) << " %, scatter-free dev mean "
              << std::scientific << (100.0 * c.meanScatterFreeDeviation) << " % max "
              << (100.0 * c.maxScatterFreeDeviation) << " %\n"
              << std::fixed;
    std::cout << std::fixed << std::setprecision(3);
    std::cout << "  depth     WEL   slab/water  scatter-free\n";
    for (double d = 40.0; d <= 290.0; d += 10.0)
        for (const auto& p : c.points)
            if (std::abs(p.depthMm - d) < 0.5) {
                std::cout << "  " << std::setw(5) << d << "  " << std::setw(7) << p.welMm
                          << "  " << std::setw(10) << p.ratio
                          << "  " << std::setw(12) << p.scatterFreeRatio << "\n";
                break;
            }
}

} // namespace

// --- harness maths: exact gates, no engine involved -----------------------

// The WEL bookkeeping is hand-computable and must be exact.
TEST(SlabPhantomTest, WaterEquivalentDepthIsExact) {
    using S = SlabPhantom;
    const std::vector<SlabLayer> stack{{50.0, S::kHuLung}, {50.0, S::kHuBone}, {100.0, S::kHuWater}};
    // REDs are the codebase HU->RED knots: lung 0.300, bone 1.400.
    EXPECT_DOUBLE_EQ(S::redOfKnot(S::kHuWater), 1.000);
    EXPECT_DOUBLE_EQ(S::redOfKnot(S::kHuLung), 0.300);
    EXPECT_DOUBLE_EQ(S::redOfKnot(S::kHuBone), 1.400);

    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 0.0), 0.0);
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 25.0), 7.5);            // 25 mm of lung
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0), 15.0);           // lung finished
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 100.0), 85.0);          // 15 + 50 * 1.4
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 150.0), 135.0);         // + 50 mm water
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 200.0), 185.0);         // exactly the stack end
    // Beyond the stack the remaining path is water by assumption, so WEL grows 1:1 with depth.
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 250.0), 235.0);
}

// The knots duplicated in SlabPhantom.cpp must be the knots PatientData actually applies.
// The lateral extent of a layer is half-open [xMinMm, xMaxMm), matching the CT fill in
// SlabPhantom.cpp. The convention is only observable AT the boundaries, so pin them explicitly:
// without this the xMm branch is dead API that the docs describe as modelling the lateral path, and
// flipping `<` to `<=` (or `>=` to `>`) goes unnoticed.
TEST(SlabPhantomTest, LateralExtentIsHalfOpen) {
    using S = SlabPhantom;
    // 50 mm of lung (RED 0.300) over x in [10, 30), water elsewhere.
    const std::vector<SlabLayer> stack{{50.0, S::kHuLung, 10.0, 30.0}};
    const double lungW = 50.0 * S::redOfKnot(S::kHuLung);   // 15.0

    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0, 9.999), 50.0);   // below xMin: water
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0, 10.0), lungW);   // xMin is INCLUDED
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0, 20.0), lungW);   // interior
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0, 29.999), lungW); // just below xMax
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0, 30.0), 50.0);    // xMax is EXCLUDED
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0, 30.001), 50.0);  // above xMax: water

    // Default argument is the central axis, which is what every existing caller uses.
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0), S::waterEquivalentDepth(stack, 50.0, 0.0));
    // Partial depth inside the column scales the same way.
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 20.0, 20.0), 6.0);
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 20.0, 40.0), 20.0);
}

TEST(SlabPhantomTest, DensityKnotsMatchTheEngineHlut) {
    Grid g;
    g.setDimensions(5, 1, 1);
    g.setSpacing(2.0, 2.0, 2.0);
    g.setOrigin(Vec3{0, 0, 0});
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(g);
    ct->allocate();
    const int hus[5] = {SlabPhantom::kHuWater, SlabPhantom::kHuLung, SlabPhantom::kHuBone, -1000, 100};
    for (int i = 0; i < 5; ++i) ct->data()[i] = static_cast<int16_t>(hus[i]);

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED();
    const auto* ed = patient.getEDVolume();
    ASSERT_NE(ed, nullptr);
    const double expected[5] = {1.000, 0.300, 1.400, 0.001, 1.100};
    for (int i = 0; i < 5; ++i)
        EXPECT_NEAR(ed->data()[i], expected[i], 1e-12) << "HU " << hus[i];
}

// --- homogeneous reduction: a real gate -----------------------------------

// With no layers the slab harness must reproduce the water phantom exactly. The golden anchors are
// the matrix-free gather PDDs of `WaterPhantomFinePixel` (same machine, field, SSD, dose grid and
// 0.5 mm fluence pixel): the two harnesses build the identical grid, CT, structures and pipeline
// call, so this is a structural identity check on SlabPhantom, not a new physics claim. The coarse
// PDD_GOLDEN_* cannot be substituted here to save time - they anchor the CUDA *direct* path, which
// differs from the matrix-free gather path by ~0.09 %, far more than the 1e-4 relative tolerance
// this gate carries. Re-baseline ONLY together with tests/validation/test_water_phantom.cpp.
TEST(SlabPhantomHomogeneousReduction, MatchesWaterPhantomPddAnchors) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (the harness runs the production matrix-free pipeline)";
#endif
    SlabPhantomConfig cfg;             // default geometry == WaterPhantom default geometry
    cfg.fluencePixelMm = 0.5;          // matches PDD_GOLDEN_FINE_* in test_water_phantom.cpp
    const auto r = SlabPhantom::compute(cfg);

    // Sampled 1 mm from the surface; the last voxels fall outside the dose grid and are skipped.
    ASSERT_GT(r.centralAxis.dose.size(), 300u);
    const double peak = *std::max_element(r.centralAxis.dose.begin(), r.centralAxis.dose.end());
    size_t dmaxIdx = 0;
    for (size_t i = 0; i < r.centralAxis.dose.size(); ++i)
        if (r.centralAxis.dose[i] > r.centralAxis.dose[dmaxIdx]) dmaxIdx = i;
    EXPECT_NEAR(r.centralAxis.position[dmaxIdx] - r.surfaceY, 13.0, 1.0);

    const double pdd[5] = {100.0 * r.centralAxis.dose[50] / peak, 100.0 * r.centralAxis.dose[100] / peak,
                           100.0 * r.centralAxis.dose[150] / peak, 100.0 * r.centralAxis.dose[200] / peak,
                           100.0 * r.centralAxis.dose[300] / peak};
    // PDD_GOLDEN_FINE_* from test_water_phantom.cpp, same 1e-4 relative tolerance.
    const double golden[5] = {83.588702, 63.837257, 48.457485, 36.670764, 20.927185};
    for (int i = 0; i < 5; ++i)
        EXPECT_NEAR(pdd[i], golden[i], 1e-4 * golden[i]) << "depth " << (i == 4 ? 300 : (i + 1) * 50);
}

// --- interface characterisation -------------------------------------------

// Baseline for the water-lung-water slab. The engine's primary term is a function of WEL depth, so
// the slab curve must sit near the water curve at the same WEL; the residual is the known type-1
// pencil-beam limitation (no lateral scatter redistribution, no interface electron transport, one
// lateral kernel per beam at the mean SSD). Tolerances are measured value + headroom, deliberately
// loose: they catch the engine getting *worse*, they do not certify it. Tighten only with real
// reference data and physics sign-off (see the note at the top of this file).
TEST_F(SlabBenchmark, LungSlabDeviationFromWelFixedPoint) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    printComparison("lung", g_runs->lungVsWater);
    const auto& c = g_runs->lungVsWater;

    // 50 mm of lung (RED 0.300) counts as 15 mm of water: the model's own shift is -35 mm.
    EXPECT_NEAR(c.expectedWelShiftMm, -35.0, 1e-9);

    // Characterisation baseline measured at this commit. The fitted rigid shift (-23.2 mm) falls
    // short of the WEL shift (-35 mm) because the model also applies inverse-square on the
    // *geometric* distance, which a depth shift cannot reproduce; the ~12 mm gap and the 6.7 %
    // residual ratio are the known type-1 pencil-beam limitation at a lung interface, not a pass.
    EXPECT_NEAR(c.bestShiftMm, -23.2, 4.0)
        << "known type-1 pencil-beam limitation: interface scatter/transport is not modelled";
    EXPECT_LE(c.fitResidualFraction, 0.02);
    EXPECT_LE(c.maxRatioDeviation, 0.10);

    // Structural gate (tight, and it is a real gate): once the correct inverse-square difference is
    // divided out, the slab curve matches the water curve at the same WEL depth to ~7e-7 relative.
    // Note this bound is an IDENTITY of the depth-only model, not a measurement of interface
    // physics - see the header. It is retained as a TRIPWIRE: a collapsed-cone engine breaks it.
    EXPECT_LE(c.maxScatterFreeDeviation, 1e-4)
        << "the model is now expected to have some interface response; re-baseline with MC data";
    // The bound above is satisfied by a statistic that never accumulates, which would make the gate
    // vacuous. Pin that it does accumulate: with a deliberately wrong SAD the inverse-square
    // correction is wrong by construction, so the same statistic must grow. If it stays at 0, the
    // accumulation is broken and the gate is dead.
    const auto skewed = compareSlabAgainstWater(g_runs->lung, g_runs->water, kNormalizeDepthMm,
                                                1.0, 0.10, 1500.0);   // SAD 500 mm off
    EXPECT_GT(skewed.maxScatterFreeDeviation, 1e-2)
        << "scatter-free statistic is not accumulating; the 1e-4 gate is vacuous";
    EXPECT_GT(skewed.maxScatterFreeDeviation, 100.0 * c.maxScatterFreeDeviation);
}

// Same for water-bone-water: bone over-counts WEL relative to water at the same geometric depth.
TEST_F(SlabBenchmark, BoneSlabDeviationFromWelFixedPoint) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    printComparison("bone", g_runs->boneVsWater);
    const auto& c = g_runs->boneVsWater;

    EXPECT_NEAR(c.expectedWelShiftMm, 20.0, 1e-9);   // 50 mm bone (RED 1.400) = 70 mm water
    // Baseline measured at this commit: the fitted shift (13.45 mm) is smaller than the WEL shift
    // (20 mm) because inverse-square is applied on the geometric depth, not the WEL depth. The
    // 3.9 % residual ratio and the 0.15 % fit residual are the known type-1 pencil-beam limitation
    // at a bone interface, not a pass.
    EXPECT_NEAR(c.bestShiftMm, 13.45, 4.0)
        << "known type-1 pencil-beam limitation: interface scatter/transport is not modelled";
    EXPECT_LE(c.fitResidualFraction, 0.02);
    EXPECT_LE(c.maxRatioDeviation, 0.08);

    // Same structural gate as the lung case: zero interface response once inverse square is removed.
    EXPECT_LE(c.maxScatterFreeDeviation, 1e-4)
        << "the model is now expected to have some interface response; re-baseline with MC data";
}

// Physical direction of the effect, which a tolerance on the numbers above would not catch if the
// sign flipped: distal to a lung slab the dose must be HIGHER than homogeneous water at the same
// geometric depth (less attenuation), and LOWER for bone. Upstream of the interface both must be
// identical to the last bit, since nothing in the model can know about the slab yet.
TEST_F(SlabBenchmark, DistalDoseMovesInThePhysicallyCorrectDirection) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    EXPECT_GT(pddAt(g_runs->lung, 200.0), pddAt(g_runs->water, 200.0));
    EXPECT_LT(pddAt(g_runs->bone, 200.0), pddAt(g_runs->water, 200.0));

    EXPECT_DOUBLE_EQ(pddAt(g_runs->lung, 50.0), pddAt(g_runs->water, 50.0));
    EXPECT_DOUBLE_EQ(pddAt(g_runs->bone, 50.0), pddAt(g_runs->water, 50.0));

    std::cout << "distal dose at 200 mm (normalised at 30 mm): water " << pddAt(g_runs->water, 200.0)
              << ", lung " << pddAt(g_runs->lung, 200.0)
              << ", bone " << pddAt(g_runs->bone, 200.0) << "\n";
}

// Lateral density response: the "shadow" question, measured on a LATERALLY INHOMOGENEOUS phantom.
//
// The slab cases above are laterally uniform, which makes any lateral statement about them
// vacuous: at a fixed geometric depth the radiological depth is the same at every x, so the profile
// shape is f(WEL) * kernel and the edge position cannot depend on density by construction. This
// case breaks that symmetry - a lung column occupying only x in [0, 30) mm - so the lateral profile
// genuinely probes whether the engine responds to density across the beam.
//
// MEASURED RESULT (200 mm depth, 2.5 mm sampling, 100 mm field, SSD 90 cm):
//   * ratio column-phantom / water-phantom is EXACTLY 1.0 (bit-identical, not approximately) at
//     every sampled x outside the column and its one-cell transition;
//   * inside the column the ratio is a smooth 1.1396 -> 1.1421 across x in [0, 30);
//   * each edge transition is a SINGLE 2.5 mm grid cell - two in all, one per edge (the
//     transitionCells == 2 assertion) - so there is no lateral penumbra around the density step.
//
// So the engine's lateral density response is a pure ray-path (radiological-depth) step with zero
// lateral scatter redistribution.
//
// THIS IS AN IDENTITY, NOT A MEASUREMENT — same status as the scatter-free bound above, and an
// earlier revision of this comment claimed otherwise. In the matrix-free model dose(v) =
// SUM_b K(v,b) * d_v. K and the fluence are IDENTICAL between the two phantoms: both have ED > 0.05
// at the surface along every ray, so the SSD calculator returns the same mean SSD and hence the same
// kernel index, and fx/fz are pure geometry. d_v is constant over b for a fixed voxel, so the kernel
// sum cancels exactly and ratio = f(WEL(v)) / f(WEL_water(v)). Off-column the WEL is equal by
// construction, so the ratio is 1 by algebra, not by observation.
//
// The decisive evidence is the WEL-neutral case in the next test: a column whose radiological depth
// equals water's EXACTLY gives in-column ratio 0.00000000000e+00 — inside the column, where this
// test appears to measure density response. So the off-column equality here carries no more
// information about physics than the central-axis identity does.
//
// Retained as a TRIPWIRE, which is what it is good for: a density-dependent kernel selection or a
// real collapsed-cone engine (R5) breaks it, and precision or interpolation changes cannot make it
// fire spuriously. `LateralWelNeutralColumnIsInvisible` is the sharper version of the same gate.
//
// Cells adjacent to the column boundary deviate and the pattern is NOT explained. An earlier revision
// blamed diverging rays clipping the column; that is contradicted by the mirrored column. For a lung
// column on +x (x in [0,30)) the last deviating cell is x=30 at 150 and 200 mm and x=32.5 at 250 mm,
// while the mirrored column on -x (x in [-30,0)) deviates at BOTH x=-32.5 and x=-35 at 200 mm. A
// single-cell geometric clip cannot be two cells wide on one side and one on the other, and x=+32.5
// at 200 mm - whose ray is inside the column for most of the slab - reads exactly 1.0. Mechanism left
// unattributed; the gate excludes boundary-adjacent cells rather than rely on an explanation.
TEST_F(SlabBenchmark, LateralDensityResponseIsRayPathOnly) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    const double depthMm = 200.0;   // distal to the slab, inside the field
    const double y = g_runs->water.surfaceY + depthMm;
    // Sample across and well past both column edges; both stay inside the magnified field.
    const auto w = sampleProfileX(*g_runs->water.dose, y, 0, -60.0, 90.0, 2.5);
    const auto l = sampleProfileX(*g_runs->lungColumn.dose, y, 0, -60.0, 90.0, 2.5);
    ASSERT_EQ(w.dose.size(), l.dose.size());
    ASSERT_GT(w.dose.size(), 40u);

    double maxOutside = 0.0, minInside = 1e30, maxInside = 0.0;
    int transitionCells = 0;
    for (size_t i = 0; i < w.dose.size(); ++i) {
        ASSERT_GT(w.dose[i], 0.0);
        const double r = l.dose[i] / w.dose[i];
        const double x = w.position[i];
        if (x <= -5.0 || x >= 45.0) {
            // All-water paths, clear of the column and of the divergence clip one cell past it.
            maxOutside = std::max(maxOutside, std::abs(r - 1.0));
        } else if (x >= 2.5 && x <= 27.5) {
            minInside = std::min(minInside, r);
            maxInside = std::max(maxInside, r);
        }
        if (i > 0) {
            const double rp = l.dose[i - 1] / w.dose[i - 1];
            if ((rp == 1.0) != (r == 1.0)) ++transitionCells;
        }
    }

    // TRIPWIRE (identity today): off-column dose must be identical to the last bit. Equal WEL makes
    // this hold by algebra, so it proves nothing about physics; it fires if kernel selection ever
    // becomes density-dependent or the engine gains real lateral transport.
    EXPECT_DOUBLE_EQ(maxOutside, 0.0);
    // CHARACTERISATION: in-column dose is higher (less attenuation along the path) by roughly the
    // extra 35 mm of water-equivalent path. This is the WEL step itself, i.e. the same depth-only
    // behaviour the central-axis tests already pin.
    EXPECT_GT(minInside, 1.10);
    EXPECT_LT(maxInside, 1.20);
    // TRIPWIRE: the step is sharp - exactly two cells change (one at each edge), no penumbra tail.
    // A lateral transport engine smears this; the identity above does not constrain it.
    EXPECT_EQ(transitionCells, 2);

    std::cout << "lateral ratio at " << depthMm << " mm: off-column max|ratio-1| = " << maxOutside
              << " (exact), in-column " << minInside << "-" << maxInside
              << ", transition cells " << transitionCells << "\n";
}

// The sharpest heterogeneity gate in this file. A lateral column of lung-then-bone whose
// water-equivalent depth is EXACTLY water's (20 mm x 0.300 + 35 mm x 1.400 = 55.0 mm WEL over a
// 55 mm path) is indistinguishable from water to a depth-only model, so the dose ratio must be
// exactly 1.0 EVERYWHERE — including inside the column, where a lung/bone interface and a density
// step both sit in the beam.
//
// This is the SAME identity as the off-column comparison above — equal WEL forces ratio 1 for any
// depth-only model — so it is not a measurement of interface physics either, and it must not be
// described as one. What makes it the sharpest tripwire in the file is WHERE the identity is tested:
// inside a column that contains two real density interfaces and a lateral boundary, with the WEL
// bookkeeping arranged to cancel exactly. Nothing but the model's depth-only, order-blind structure
// keeps the ratio at 1 there, so an engine with interface physics or order-dependent transport breaks
// this test while its WEL arithmetic remains correct. A collapsed-cone or Monte-Carlo engine cannot
// reproduce it: reversed layer order changes electron transport, and a lung/bone interface produces a
// lateral fluence imbalance and an interface dose perturbation.
//
// The reversed-stack check is the sharper half. Below the stack the two orders have identical WEL by
// construction (they differ only WITHIN it, where the profiles are not sampled), so any engine that
// cares about layer ORDER at all must separate them somewhere distal. It passes today because this
// engine does not.
//
// The test design came from trying to break the "lateral response is a measurement" claim in the
// previous revision; it disproved it, and this gate is the useful thing that came out of that.
TEST_F(SlabBenchmark, LateralWelNeutralColumnIsInvisible) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    // The stack really is WEL-neutral, on the axis and inside the column.
    ASSERT_DOUBLE_EQ(SlabPhantom::waterEquivalentDepth(g_runs->welNeutral.layers, 130.0, 15.0), 130.0);
    ASSERT_DOUBLE_EQ(SlabPhantom::waterEquivalentDepth(g_runs->welNeutral.layers, 130.0, -40.0), 130.0);

    // +-50 mm stays inside the magnified field at all three depths (half-width 50*(1000-100+d)/1000
    // is 52.5 mm at 250 mm depth), and spans both the column and clear water on either side.
    for (const double depthMm : {150.0, 200.0, 250.0}) {
        const auto w = sampleProfileX(*g_runs->water.dose, g_runs->water.surfaceY + depthMm,
                                      0, -50.0, 50.0, 2.5);
        const auto n = sampleProfileX(*g_runs->welNeutral.dose, g_runs->welNeutral.surfaceY + depthMm,
                                      0, -50.0, 50.0, 2.5);
        const auto v = sampleProfileX(*g_runs->welNeutralReversed.dose,
                                      g_runs->welNeutralReversed.surfaceY + depthMm,
                                      0, -50.0, 50.0, 2.5);
        ASSERT_EQ(w.dose.size(), n.dose.size());
        ASSERT_EQ(w.dose.size(), v.dose.size());

        // Two regions are asserted separately. IN-COLUMN is the interesting one: two real density
        // interfaces sit in the path and the answer is still exactly water's. CLEAR is off-column,
        // where equal WEL makes the result an identity. The single cell adjacent to the column
        // boundary is excluded from both - it deviates at some depths (1.034 at x = 30, 150 mm;
        // 1.018 at x = 32.5, 250 mm; nothing at 200 mm) and the mechanism is not established, see
        // the note in LateralDensityResponseIsRayPathOnly.
        double inCol = 0.0, clear = 0.0, orderIn = 0.0, edge = 0.0;
        size_t nIn = 0, nClear = 0;
        for (size_t i = 0; i < w.dose.size(); ++i) {
            const double x = w.position[i];
            if (!(w.dose[i] > 0.0)) continue;   // outside the field: 0/0 is not a ratio
            const double r = n.dose[i] / w.dose[i];
            const double ro = n.dose[i] / v.dose[i];
            if (x >= 2.5 && x <= 27.5)       { inCol = std::max(inCol, std::abs(r - 1.0));
                                               orderIn = std::max(orderIn, std::abs(ro - 1.0)); ++nIn; }
            else if (x <= -5.0 || x >= 37.5) { clear = std::max(clear, std::abs(r - 1.0)); ++nClear; }
            else                               edge = std::max(edge, std::abs(r - 1.0));
        }
        ASSERT_GT(nIn, 8u) << "depth " << depthMm << ": too few in-column samples";
        ASSERT_GT(nClear, 8u) << "depth " << depthMm << ": too few clear samples";

        // ANTI-VACUITY: if the lateral column were silently ignored (the CT-fill bug this harness
        // already guards elsewhere), the ratio here would also be exactly 1.0 and this test would
        // pass while proving nothing. So first show that the SAME geometry with a non-neutral WEL
        // does move the dose, using the lung column already computed at the same lateral extent.
        {
            const auto lw = sampleProfileX(*g_runs->lungColumn.dose,
                                           g_runs->lungColumn.surfaceY + depthMm, 0, -50.0, 50.0, 2.5);
            double lungIn = 0.0;
            for (size_t i = 0; i < w.dose.size() && i < lw.dose.size(); ++i)
                if (w.dose[i] > 0.0 && lw.position[i] >= 2.5 && lw.position[i] <= 27.5)
                    lungIn = std::max(lungIn, std::abs(lw.dose[i] / w.dose[i] - 1.0));
            ASSERT_GT(lungIn, 0.05) << "depth " << depthMm
                                    << ": lateral column has no effect at all, so the WEL-neutral "
                                       "result below is vacuous";
        }
        // TRIPWIRE (identity today): inside the column the WEL-neutral stack is indistinguishable
        // from water to the last bit. Held at 1 only by the model's depth-only structure, so an
        // engine with interface physics breaks it while its WEL arithmetic stays correct.
        EXPECT_DOUBLE_EQ(inCol, 0.0) << "depth " << depthMm << " in-column";
        // TRIPWIRE: lung-then-bone indistinguishable from bone-then-lung. Below the stack the two
        // orders share the same WEL, so any order-dependent engine must separate them distally.
        EXPECT_DOUBLE_EQ(orderIn, 0.0) << "depth " << depthMm << " reversed order";
        // TRIPWIRE: off-column equality is an identity of equal WEL, kept for kernel-selection drift.
        EXPECT_DOUBLE_EQ(clear, 0.0) << "depth " << depthMm << " off-column";
        std::cout << "WEL-neutral column at " << depthMm << " mm: in-column max|ratio-1| = " << inCol
                  << ", reversed-order = " << orderIn << ", off-column = " << clear
                  << ", boundary-adjacent = " << edge << "\n";
    }
}

// Field-edge position for the laterally UNIFORM slabs. Kept as a cheap sanity bound on the harness
// geometry only. The edge positions here are density-independent BY CONSTRUCTION (see the test
// above), so the near-equality of these three numbers is not evidence about scatter.
TEST_F(SlabBenchmark, LateralEdgeAtSlabDepthIsCharacterised) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    // Depth of the 50 % dose fall-off on the +x side of the profile, in mm from the axis.
    auto edge = [](const DoseMatrix& d, double depthMm, double surfaceY) {
        const auto p = sampleProfileX(d, surfaceY + depthMm, 0, 0.0, 120.0, 0.25);
        if (p.dose.empty()) return std::numeric_limits<double>::quiet_NaN();
        const double half = 0.5 * p.dose.front();
        for (size_t i = 0; i < p.dose.size(); ++i)
            if (p.dose[i] < half) return p.position[i];
        return p.position.back();
    };

    const double we = edge(*g_runs->water.dose, 200.0, g_runs->water.surfaceY);
    const double le = edge(*g_runs->lung.dose, 200.0, g_runs->lung.surfaceY);
    const double be = edge(*g_runs->bone.dose, 200.0, g_runs->bone.surfaceY);
    std::cout << "50% field edge at 200 mm depth: water " << we << " mm, lung " << le
              << " mm (delta " << le - we << "), bone " << be << " mm (delta " << be - we << ")\n";

    // The 100 mm field magnifies to 100 * (1000 - 100 + 200) / 1000 = 110 mm wide at that depth, so
    // the half-width sits near 55 mm; the STF margin and kernel penumbra widen it further.
    EXPECT_GT(we, 50.0);
    EXPECT_LT(we, 70.0);
    // The slab must not move the geometric field edge by more than a penumbra width. If it did, the
    // heterogeneity would be leaking into the collimator model rather than the patient.
    EXPECT_NEAR(le, we, 5.0);
    EXPECT_NEAR(be, we, 5.0);
}

// The slab must actually reach the dose grid: the ED volume drives both the radiological depth and
// the kernel SSD selection, so a silently-uniform CT would make every test above vacuous. This also
// pins the CT flat-index convention the ray tracers read (DICOM row-major, not dose-grid order).
TEST_F(SlabBenchmark, SlabGeometryReachesTheDoseGrid) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    const auto& r = g_runs->lung;
    ASSERT_TRUE(r.dose);
    const auto dims = r.dose->getGrid().getDimensions();
    EXPECT_GT(r.dose->getMax(), 0.0);
    EXPECT_EQ(dims[0], 120u);   // 300 mm / 2.5 mm
    EXPECT_EQ(dims[1], 120u);
    EXPECT_EQ(dims[2], 120u);
    EXPECT_EQ(r.welDepthMm.size(), r.centralAxis.position.size());

    // The heterogeneity must change the central-axis dose distal to the slab and leave it untouched
    // proximal to it. If the CT were filled in the wrong index order, the slab would be read as
    // lateral bands and the central axis would be identical to water.
    EXPECT_NE(pddAt(r, 200.0), pddAt(g_runs->water, 200.0));
    EXPECT_DOUBLE_EQ(pddAt(r, 60.0), pddAt(g_runs->water, 60.0));
}

} // namespace optirad::tests
