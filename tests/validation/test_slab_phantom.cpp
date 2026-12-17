#include <gtest/gtest.h>
#include "validation/SlabPhantom.hpp"
#include "core/PatientData.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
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
// The gap between the fitted rigid shift and the WEL shift (-23.2 mm against -35 mm for lung,
// +13.45 mm against +20 mm for bone, residuals 0.33 % and 0.15 %) is NOT a finding, and do not
// promote it. It is a property of the fit, not of the model: compareSlabAgainstWater aligns the two
// curves with a SHIFT only, while they differ by a slowly-varying MULTIPLICATIVE factor - the
// engine's (SAD/geoDist)^2 is carried on geometric depth in the slab curve and on d + shift in the
// reference waterN. A shift cannot absorb a multiplicative mismatch, so the fit lands at a
// compromise and leaves a residual; the gap is where that compromise sits. Canonical statement:
// docs/dose.md, "Requirements carried into the collapsed-cone work (R5)", requirement 3.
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

// HU -> RED implemented independently of the source from the five knots in docs/core.md, "HU ->
// Electron Density Conversion". Deliberately the knot-interpolation form, NOT the per-segment closed
// forms printed in that table: the doc's algebra is equivalent but rounds differently and disagrees
// with the shipped curve at 621 of the 65,536 int16 values (docs/core.md says so). Written in a
// different shape from the implementation (explicit segment search, no shared code) so a mistake in
// one does not reproduce in the other. Same five knots as the engine, so this is a drift guard on the
// knots, not an independent check that the curve is right;
// `DensityKnotsMatchTheEngineHlut` pins the same knots as literal numbers.
double refRed(int hu) {
    constexpr int kHu[5] = {-1000, -700, 0, 100, 1000};
    constexpr double kRed[5] = {0.001, 0.300, 1.000, 1.100, 1.400};
    if (hu <= kHu[0]) return kRed[0];
    if (hu >= kHu[4]) return kRed[4];
    int k = 0;
    while (k + 1 < 5 && hu > kHu[k + 1]) ++k;
    return kRed[k] + (kRed[k + 1] - kRed[k]) * (hu - kHu[k]) / double(kHu[k + 1] - kHu[k]);
}

/// Layer-HU-vs-expected-WEL assertion mode: the radiological path length to a grid-aligned depth,
/// built voxel by voxel from the layer HU list - each voxel takes the material of the layer
/// containing its depth START (the rule the CT fill applies) and its density from `refRed`. It calls
/// neither `SlabPhantom::waterEquivalentDepth` nor the engine's curve, so it can be used to check
/// the harness's own arithmetic at HU that are not knots of the curve.
///
/// Only valid where `depthMm` is a multiple of `res`: that is the only place the harness's linear
/// interpolation inside a layer and this voxel sum agree exactly.
double welFromLayerHu(const std::vector<SlabLayer>& layers, double depthMm, double res,
                      double xMm = 0.0) {
    const long n = std::lround(depthMm / res);
    double wel = 0.0;
    for (long i = 0; i < n; ++i) {
        const double start = i * res;
        int hu = 0;                       // past the configured stack: water
        bool covered = true;
        double acc = 0.0;
        for (const auto& layer : layers) {
            const double prev = acc;
            acc += layer.thicknessMm;
            if (start >= prev - 1e-9 && start < acc - 1e-9) {
                hu = layer.hu;
                covered = xMm >= layer.xMinMm && xMm < layer.xMaxMm;
                break;
            }
        }
        wel += res * (covered ? refRed(hu) : 1.0);
    }
    return wel;
}

/// Voxels the CT fill assigns to layer `index`: voxel i covers depth i*res and takes the layer whose
/// half-open [bounds[l], bounds[l+1]) contains it (SlabPhantom::compute). A direct transcription of
/// the fill's own test, so it is the truth the harness's snapping is measured against.
double fillThickness(const std::vector<SlabLayer>& stack, size_t index, double res) {
    std::vector<double> bounds(stack.size() + 1, 0.0);
    for (size_t l = 0; l < stack.size(); ++l) bounds[l + 1] = bounds[l] + stack[l].thicknessMm;
    const long n = static_cast<long>(std::ceil(bounds.back() / res)) + 4;
    long hits = 0;
    for (long i = 0; i < n; ++i) {
        const double depth = static_cast<double>(i) * res;
        for (size_t l = 0; l < stack.size(); ++l)
            if (depth >= bounds[l] && depth < bounds[l + 1]) {
                if (l == index) ++hits;
                break;
            }
    }
    return static_cast<double>(hits) * res;
}

/// Index of the first voxel the fill places at or above depth `b`: the fill's own boundary rule,
/// derived without `ceil(b / res)`.
long fillBoundaryIndex(double b, double res) {
    long i = static_cast<long>(std::floor(b / res));
    if (i < 0) i = 0;
    while (static_cast<double>(i) * res < b) ++i;
    return i;
}

/// Checks the harness's own WEL curve against `welFromLayerHu` at every grid-aligned sample depth.
void expectWelCurveMatchesLayerHu(const SlabPhantomResult& r, double stepMm = 2.5) {
    ASSERT_FALSE(r.welDepthMm.empty());
    ASSERT_NEAR(r.resolutionMm, stepMm, 1e-12) << "the reference sums whole voxels";
    int checked = 0;
    for (size_t i = 0; i < r.centralAxis.position.size(); ++i) {
        const double d = r.centralAxis.position[i] - r.surfaceY;
        if (std::abs(d / stepMm - std::nearbyint(d / stepMm)) > 1e-9) continue;
        EXPECT_NEAR(r.welDepthMm[i], welFromLayerHu(r.layers, d, stepMm), 1e-9)
            << "at depth " << d << " mm";
        ++checked;
    }
    EXPECT_GT(checked, 50) << "the curve is sampled at depths that are not on the voxel grid";
}

struct SlabRuns {
    SlabPhantomResult water;
    SlabPhantomResult lung;
    SlabPhantomResult bone;
    SlabPhantomResult lungColumn;
    SlabPhantomResult anatomy;
    SlabPhantomResult anatomyCoarse;
    SlabPhantomResult welNeutral;
    SlabPhantomResult welNeutralReversed;
    SlabComparison lungVsWater;
    SlabComparison boneVsWater;
    SlabComparison anatomyVsWater;
};

// Lateral extent of the off-axis lung column used by the lateral-inhomogeneity case. The boundary
// is deliberately kept strictly inside the 100 mm field (edges at +-50 mm at the surface) so the
// column edge and the field edge cannot be confused.
constexpr double kColumnXMinMm = 0.0;
constexpr double kColumnXMaxMm = 30.0;

// Anatomy-like HU: what CT reports, not knots of the HU->RED curve. `SlabLayer::hu` accepts any
// int16 value because the density comes from `PatientData::relativeElectronDensity`, and these
// three exercise that. They are ATTRIBUTED values, not commissioning data (status of the curve:
// docs/core.md, "HU -> Electron Density Conversion"). Where they came from, and how they sit
// against the ROI and HU-band statistics of the cohort under data/dicom, is recorded in docs/dose.md
// ("WaterPhantom and SlabPhantom", *Where the anatomy HU come from*); a measurement does not belong
// in a test file.
constexpr int kAnatomyLungHu = -812;
constexpr int kAnatomyRibHu = 243;
constexpr int kAnatomyDenseBoneHu = 909;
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
        // Real-anatomy HU, not knots: a lung band at HU -812, a rib band at HU 243 and a dense-bone
        // band at HU 909, all of which the harness could not express at all when densities were
        // restricted to the five knots. Boundaries stay on the 2.5 mm grid so this case isolates the
        // HU expressiveness from the quantisation issue.
        r.anatomy = SlabPhantom::compute(slabConfig({
            {kSlabTopMm, SlabPhantom::kHuWater},
            {50.0, kAnatomyLungHu},
            {25.0, kAnatomyRibHu},
            {10.0, kAnatomyDenseBoneHu},
            {300.0 - kSlabTopMm - 85.0, SlabPhantom::kHuWater}}));
        // The same stack on a 5 mm grid. Every boundary is still a multiple of the resolution, and 5
        // is exactly representable, so quantisation stays a no-op - but the RESULT now carries a
        // resolution other than the default, which is what makes the `r.resolutionMm` guard in
        // `expectWelCurveMatchesLayerHu` able to fail.
        {
            SlabPhantomConfig coarse = slabConfig({
                {kSlabTopMm, SlabPhantom::kHuWater},
                {50.0, kAnatomyLungHu},
                {25.0, kAnatomyRibHu},
                {10.0, kAnatomyDenseBoneHu},
                {300.0 - kSlabTopMm - 85.0, SlabPhantom::kHuWater}});
            coarse.resolutionMm = 5.0;
            r.anatomyCoarse = SlabPhantom::compute(coarse);
        }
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
        r.anatomyVsWater = compareSlabAgainstWater(r.anatomy, r.water, kNormalizeDepthMm);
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
    EXPECT_DOUBLE_EQ(S::redOfHu(S::kHuWater), 1.000);
    EXPECT_DOUBLE_EQ(S::redOfHu(S::kHuLung), 0.300);
    EXPECT_DOUBLE_EQ(S::redOfHu(S::kHuBone), 1.400);

    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 0.0), 0.0);
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 25.0), 7.5);            // 25 mm of lung
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 50.0), 15.0);           // lung finished
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 100.0), 85.0);          // 15 + 50 * 1.4
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 150.0), 135.0);         // + 50 mm water
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 200.0), 185.0);         // exactly the stack end
    // Beyond the stack the remaining path is water by assumption, so WEL grows 1:1 with depth.
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 250.0), 235.0);
}

// Every boundary above is a multiple of the 2.5 mm voxel grid, so quantisation must be a no-op
// there - that is what keeps the engine anchors in this file meaningful. It must also be a no-op
// bit-for-bit, not merely to tolerance: the quantised path is the one `compareSlabAgainstWater`
// now uses, and if snapping perturbed an aligned stack then every deviation recorded in this file
// would be a different measurement than the one it claims to be.
TEST(SlabPhantomTest, GridAlignedStacksAreUnaffectedByQuantisation) {
    using S = SlabPhantom;
    const std::vector<std::vector<SlabLayer>> stacks = {
        {{50.0, S::kHuLung}, {50.0, S::kHuBone}, {100.0, S::kHuWater}},
        {{50.0, S::kHuLung, 10.0, 30.0}},
        {{75.0, S::kHuWater}, {50.0, S::kHuLung}, {175.0, S::kHuWater}},
        {{75.0, S::kHuWater}, {20.0, S::kHuLung, 0.0, 30.0},
         {35.0, S::kHuBone, 0.0, 30.0}, {135.0, S::kHuWater}},
    };
    for (const auto& stack : stacks)
        for (double d = 0.0; d <= 300.0 + 1e-9; d += 0.25)
            for (const double x : {-40.0, 0.0, 10.0, 20.0, 29.999, 30.0}) {
                const double nominal = S::waterEquivalentDepth(stack, d, x, 0.0);
                const double quantised = S::waterEquivalentDepth(stack, d, x, 2.5);
                ASSERT_EQ(std::memcmp(&nominal, &quantised, sizeof(double)), 0)
                    << "depth " << d << " x " << x << ": " << nominal << " vs " << quantised;
            }
}

// KNOWN LIMITATION, bounded. `SlabPhantomConfig::resolutionMm` is public, so a caller can pick a
// resolution the harness was never run at. The snapping rule is exact when the QUOTIENT
// `boundary / resolutionMm` is exact in double arithmetic, which is a property of the resolution's
// binary representability and NOT of the boundary's depth or alignment: 10.5 is exactly 15 * 0.7, yet
// 10.5 / 0.7 is 15.000000000000002, so ceil() returns 16 and the harness snaps one voxel further than
// the fill. At the shipped 2.5 every quotient of a grid multiple is exact and the two agree
// everywhere; at 0.7 they do not, and no tolerance fixes it - the boundary that misfires here is an
// EXACT multiple, precisely the case `QuantisedThicknessMatchesTheVoxelFillAtUlpOffBoundaries`
// forbids snapping down. So what is pinned is the BOUND, not agreement: one voxel per boundary, in
// both directions.
TEST(SlabPhantomTest, NonRepresentableResolutionDivergesByOneVoxelPerBoundary) {
    using S = SlabPhantom;
    const double bad = 0.7;    // not exactly representable
    const double good = 2.5;   // dyadic: 5 * 2^-1

    // The mechanism, stated as a fact rather than inferred from the sweep.
    ASSERT_DOUBLE_EQ(15.0 * bad, 10.5) << "10.5 IS a multiple of 0.7 in real arithmetic";
    ASSERT_GT(10.5 / bad, 15.0) << "and the quotient is still not exact in doubles";

    // Per boundary, measured THROUGH the shipped function: on a two-layer stack whose first layer is
    // `b` thick, `quantisedLayerThickness(..., 0, res)` is exactly the snapped position of `b`.
    // Compared against the fill's own rule, at most one voxel apart - and misfiring in BOTH
    // directions, so the bound is tight and not a systematic bias a one-sided correction could
    // absorb. An epsilon inside the snap removes every overshoot: that is what makes this pin
    // distinguish "the resolution is not representable" from "the snapping is too generous".
    int above = 0, below = 0;
    const auto snappedBoundary = [](double b, double res) {
        const std::vector<SlabLayer> probe{{b, SlabPhantom::kHuWater}, {1e4, SlabPhantom::kHuWater}};
        return SlabPhantom::quantisedLayerThickness(probe, 0, res);
    };
    for (const double res : {bad, good}) {
        for (long k = 1; k <= 20000; ++k) {
            const double b = static_cast<double>(k) * res;
            const double snapped = snappedBoundary(b, res);
            const double filled = static_cast<double>(fillBoundaryIndex(b, res)) * res;
            ASSERT_LE(std::abs(snapped - filled), res + 1e-9) << "res " << res << " multiple " << k;
            if (res == bad) { if (snapped > filled + 1e-9) ++above;
                              if (snapped < filled - 1e-9) ++below; }
            if (res == good) ASSERT_LE(std::abs(snapped - filled), 1e-9)
                                  << "res " << res << " multiple " << k;
        }
        // Non-multiples too: the bound must not depend on the boundary being near a grid line.
        for (long m = 1; m <= 20000; ++m) {
            const double b = static_cast<double>(m) * 0.31;   // unrelated to either grid
            const double snapped = snappedBoundary(b, res);
            const double filled = static_cast<double>(fillBoundaryIndex(b, res)) * res;
            ASSERT_LE(std::abs(snapped - filled), res + 1e-9) << "res " << res << " probe " << m;
            if (res == bad) { if (snapped > filled + 1e-9) ++above;
                              if (snapped < filled - 1e-9) ++below; }
            if (res == good) ASSERT_LE(std::abs(snapped - filled), 1e-9)
                                  << "res " << res << " probe " << m;
        }
    }
    EXPECT_GT(above, 0) << "the bound is vacuous if the harness never overshoots at res 0.7";
    EXPECT_GT(below, 0) << "the bound is vacuous if the harness never undershoots at res 0.7";

    // Per layer: the thickness is the difference of TWO independently snapped boundaries, so the
    // per-boundary bound composes to two voxels there - and at 2.5 the two agree exactly.
    const std::vector<std::vector<SlabLayer>> stacks = {
        {{10.5, S::kHuLung}, {20.0, S::kHuWater}},
        {{42.0, S::kHuWater}, {77.0, S::kHuLung}, {79.42, S::kHuBone}, {77.78, S::kHuWater}},
        {{75.0, S::kHuWater}, {51.25, S::kHuLung}, {173.75, S::kHuWater}},
    };
    for (const auto& stack : stacks) {
        for (size_t l = 0; l < stack.size(); ++l) {
            EXPECT_LE(std::abs(S::quantisedLayerThickness(stack, l, bad) -
                               fillThickness(stack, l, bad)), 2.0 * bad + 1e-9)
                << "layer " << l << " at res " << bad;
            EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(stack, l, good),
                             fillThickness(stack, l, good))
                << "layer " << l << " at the shipped resolution";
        }
        // What IS conserved at any resolution: snapping is monotone, so the per-layer thicknesses
        // telescope and the stack still spans exactly the snapped path length. Individual layers may
        // widen, shrink or vanish; the total does not.
        double total = 0.0;
        double nominal = 0.0;
        for (const auto& layer : stack) nominal += layer.thicknessMm;
        for (size_t l = 0; l < stack.size(); ++l) total += S::quantisedLayerThickness(stack, l, bad);
        EXPECT_NEAR(total, std::ceil(nominal / bad) * bad, 1e-9) << "stack of " << stack.size();
    }
}

// The engine assigns each voxel the material of the layer containing its depth START, so a layer
// whose boundaries leave the voxel grid is quantised to it. The expected WEL must integrate the
// thickness the engine actually built, or the harness predicts a phantom that does not exist and
// the scatter-free gate in this file fires as a FALSE POSITIVE on perfectly good geometry.
//
// 51.25 mm of lung starting at 75 mm: the far boundary is half a voxel short of 126.25, so the
// layer really occupies 52.5 mm. The nominal maths under-counts the lung by 1.25 mm, which at
// RED 0.300 is 0.875 mm of WEL - and the engine's dose is a steep function of WEL there.
TEST(SlabPhantomTest, NonAlignedLayerIsQuantisedToTheVoxelGrid) {
    using S = SlabPhantom;
    const std::vector<SlabLayer> stack{{75.0, S::kHuWater}, {51.25, S::kHuLung}, {173.75, S::kHuWater}};

    EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(stack, 0, 2.5), 75.0);   // aligned: untouched
    EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(stack, 1, 2.5), 52.5);   // snapped outward
    EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(stack, 2, 2.5), 172.5);
    // A non-positive resolution is the explicit opt-out and returns the nominal value.
    EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(stack, 1, 0.0), 51.25);

    // The DEFAULTED resolution argument must be the grid the CT is built on, not an opt-out. This
    // stack is the shortest way to say so: on a grid-aligned stack both paths agree bit-for-bit, so
    // every other default-argument call in this file would still pass if the default became 0.0.
    EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(stack, 1), 52.5);
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 200.0),
                     S::waterEquivalentDepth(stack, 200.0, 0.0, 2.5));
    EXPECT_NE(S::waterEquivalentDepth(stack, 200.0),
              S::waterEquivalentDepth(stack, 200.0, 0.0, 0.0));

    // Proximal to the interface nothing changes. Distal to it the quantised WEL is LOWER, because
    // the extra half-voxel of lung displaces an equal thickness of water: the sign follows the
    // density contrast, not the thickness change.
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 75.0, 0.0, 2.5),
                     S::waterEquivalentDepth(stack, 75.0, 0.0, 0.0));
    EXPECT_DOUBLE_EQ(S::waterEquivalentDepth(stack, 100.0, 0.0, 2.5),
                     S::waterEquivalentDepth(stack, 100.0, 0.0, 0.0));
    EXPECT_LT(S::waterEquivalentDepth(stack, 200.0, 0.0, 2.5),
              S::waterEquivalentDepth(stack, 200.0, 0.0, 0.0));
    // The difference is exactly the extra quantised thickness times the density contrast, and it is
    // constant past the slab.
    const double extra = S::quantisedLayerThickness(stack, 1, 2.5) - 51.25;   // 1.25 mm
    EXPECT_NEAR(S::waterEquivalentDepth(stack, 200.0, 0.0, 2.5) -
                S::waterEquivalentDepth(stack, 200.0, 0.0, 0.0),
                extra * (S::redOfHu(S::kHuLung) - 1.0), 1e-12);
    EXPECT_NEAR(S::waterEquivalentDepth(stack, 300.0, 0.0, 2.5) -
                S::waterEquivalentDepth(stack, 300.0, 0.0, 0.0),
                extra * (S::redOfHu(S::kHuLung) - 1.0), 1e-12);
}

// The outward snap must be the fill's own rule with NO tolerance on either side of it. A boundary a
// few ULPs above a grid multiple admits the voxel that starts on that multiple, because the fill's
// test is `depth >= bound`; a tolerance (or an epsilon inside the snap) pushes the boundary back DOWN
// onto the multiple and hands that voxel to the layer below - the harness then predicts a phantom the
// fill did not build, and the error is a whole voxel of the wrong material. `quantisedLayerThickness`
// is therefore checked against a direct transcription of the fill's voxel test, which pins the
// behaviour in both directions rather than favouring one convention.
TEST(SlabPhantomTest, QuantisedThicknessMatchesTheVoxelFillAtUlpOffBoundaries) {
    using S = SlabPhantom;

    // 1.25 mm of lung starting at 76.25 mm, so its far boundary is 77.5 mm plus a few ULPs. The fill
    // gives that layer the voxel starting at 77.5; a snapped-with-tolerance boundary gives it none.
    const std::vector<SlabLayer> ulp{{76.25, S::kHuWater}, {1.25 + 1e-13, S::kHuLung},
                                     {222.5, S::kHuWater}};
    ASSERT_GT(76.25 + 1.25 + 1e-13, 77.5) << "the boundary must sit ABOVE the grid multiple";
    ASSERT_DOUBLE_EQ(fillThickness(ulp, 1, 2.5), 2.5) << "the fill no longer gives this layer a voxel";
    for (size_t l = 0; l < ulp.size(); ++l)
        EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(ulp, l, 2.5), fillThickness(ulp, l, 2.5))
            << "layer " << l;

    // The mirror case: the NEAR boundary exactly on a grid multiple, the far one a few ULPs above the
    // next. A "both boundaries are on the grid, within tolerance" shortcut returns the nominal 2.5 mm
    // here, while the fill hands this layer the voxel starting at 77.5 as well - 5 mm.
    const std::vector<SlabLayer> ulp2{{75.0, S::kHuWater}, {2.5 + 1e-13, S::kHuLung},
                                      {222.5, S::kHuWater}};
    ASSERT_DOUBLE_EQ(75.0 / 2.5, 30.0) << "the near boundary must be exactly on the grid";
    ASSERT_GT((75.0 + 2.5 + 1e-13) / 2.5, 31.0) << "the far boundary must sit ABOVE a grid multiple";
    ASSERT_DOUBLE_EQ(fillThickness(ulp2, 1, 2.5), 5.0) << "the fill changed its voxel assignment";
    for (size_t l = 0; l < ulp2.size(); ++l)
        EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(ulp2, l, 2.5), fillThickness(ulp2, l, 2.5))
            << "layer " << l;

    // The same identity on aligned, off-grid and ULP-off boundaries, so the rule cannot be "fixed"
    // by a tolerance that only flatters one class of boundary.
    const std::vector<std::vector<SlabLayer>> stacks = {
        {{50.0, S::kHuLung}, {50.0, S::kHuBone}, {100.0, S::kHuWater}},
        {{75.0, S::kHuWater}, {51.25, S::kHuLung}, {173.75, S::kHuWater}},
        {{76.25, S::kHuWater}, {51.25 + 1e-13, S::kHuLung}, {172.5, S::kHuWater}},
        {{97.29, S::kHuWater}, {89.62, S::kHuLung}, {35.59, S::kHuBone}, {46.64, S::kHuWater}},
        {{109.84, S::kHuWater}, {86.39, S::kHuLung}, {51.27, S::kHuBone}},
    };
    for (const auto& stack : stacks)
        for (size_t l = 0; l < stack.size(); ++l)
            EXPECT_DOUBLE_EQ(S::quantisedLayerThickness(stack, l, 2.5), fillThickness(stack, l, 2.5))
                << "layer " << l << " of a " << stack.size() << "-layer stack";
}

// The consequence that matters: on non-aligned geometry the engine's dose curve sits at the
// QUANTISED WEL, so the scatter-free deviation the 1e-4 gate measures is orders of magnitude
// smaller once the expected WEL matches the phantom the engine built. `compareSlabAgainstWater`
// takes the resolution from the result, so replaying the SAME dose curves with `resolutionMm = 0`
// re-runs the nominal-thickness arithmetic on identical dose.
TEST_F(SlabBenchmark, NonAlignedSlabStaysWithinTheScatterFreeGate) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    auto slab = SlabPhantom::compute(slabConfig({
        {kSlabTopMm, SlabPhantom::kHuWater},
        {51.25, SlabPhantom::kHuLung},
        {300.0 - kSlabTopMm - 51.25, SlabPhantom::kHuWater}}));
    // Assert the geometry the case depends on directly, so a change of alignment reports itself as
    // that rather than as a deviation number someone will be tempted to widen.
    ASSERT_NE(SlabPhantom::quantisedLayerThickness(slab.layers, 1, 2.5), 51.25)
        << "the 51.25 mm layer is now grid-aligned, so this case no longer has a boundary to test";
    ASSERT_DOUBLE_EQ(SlabPhantom::quantisedLayerThickness(slab.layers, 1, 2.5), 52.5);

    const auto quantised = compareSlabAgainstWater(slab, g_runs->water, kNormalizeDepthMm);

    slab.resolutionMm = 0.0;   // nominal-thickness arithmetic, on identical dose curves
    const auto nominal = compareSlabAgainstWater(slab, g_runs->water, kNormalizeDepthMm);

    std::cout << "non-aligned slab (51.25 mm lung at 75 mm): scatter-free deviation nominal WEL "
              << nominal.maxScatterFreeDeviation << ", quantised WEL "
              << quantised.maxScatterFreeDeviation << "\n";

    EXPECT_LE(quantised.maxScatterFreeDeviation, 1e-4)
        << "quantised expected WEL must track the phantom the engine builds";
    EXPECT_GT(nominal.maxScatterFreeDeviation, 1e-4)
        << "nominal thicknesses no longer mispredict the phantom the engine builds, so the "
           "quantised path is doing nothing here";
    EXPECT_GT(nominal.maxScatterFreeDeviation, 10.0 * quantised.maxScatterFreeDeviation);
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
    const double lungW = 50.0 * S::redOfHu(S::kHuLung);   // 15.0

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

// The harness must predict density with the curve the ENGINE applies, not with a copy of it: a
// duplicated knot table would let it predict from the numbers it is checked against. `redOfHu` is a
// pass-through to `PatientData::relativeElectronDensity`, so what is pinned here is that
// pass-through against `refRed` - a second implementation of the same five knots, written in a
// different shape (explicit segment search, no shared code) so a mistake in one does not reproduce
// in the other.
//
// That is a DRIFT guard, not a correctness guard: both transcriptions carry the same five knots, so
// a uniformly wrong curve passes this and passes `DensityKnotsMatchTheEngineHlut` too. Only
// `welFromLayerHu` rebuilds WEL by a different rule. What this test does close is the gap between
// knots - the harness query is now compared to the engine's table at HU that are not knots.
TEST(SlabPhantomTest, HarnessDensityMatchesASecondImplementation) {
    // Knots, the values either side of every knot, and the arbitrary-HU anatomy cases below.
    const int probes[] = {-32768, -1001, -1000, -999, -951, -950, -812, -701, -700, -699,
                          -1, 0, 1, 99, 100, 101, 108, 243, 550, 909, 999, 1000, 1001, 32767};
    for (const int hu : probes) {
        EXPECT_DOUBLE_EQ(SlabPhantom::redOfHu(hu), refRed(hu)) << "HU " << hu;
    }

    // And the engine's own conversion must agree with the harness query, voxel by voxel.
    Grid g;
    g.setDimensions(static_cast<size_t>(std::size(probes)), 1, 1);
    g.setSpacing(2.0, 2.0, 2.0);
    g.setOrigin(Vec3{0, 0, 0});
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(g);
    ct->allocate();
    for (size_t i = 0; i < std::size(probes); ++i)
        ct->data()[i] = static_cast<int16_t>(probes[i]);
    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED();
    const auto* ed = patient.getEDVolume();
    ASSERT_NE(ed, nullptr);
    for (size_t i = 0; i < std::size(probes); ++i)
        EXPECT_DOUBLE_EQ(ed->data()[i], SlabPhantom::redOfHu(probes[i])) << "HU " << probes[i];
}

// The five knots, asserted as literal numbers. The test above compares against a reference derived
// from the same constants it lists, so without this a knot could drift in BOTH and still pass.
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

// --- real-anatomy HU: the harness can express what CT actually reports -------------------------

// The density a layer carries comes from the engine's curve, so an arbitrary HU must produce exactly
// what that curve says - interpolated, not snapped to a knot. HU 300, 99, 101 and -699 are not knots
// and must not be rounded to one.
TEST(SlabPhantomTest, ArbitraryLayerHuGetsTheEngineCurveValue) {
    struct { int hu; double red; } cases[] = {
        {kAnatomyLungHu, 0.18837333333333331},
        {108,            1.1026666666666667},
        {kAnatomyRibHu,  1.1476666666666668},
        {kAnatomyDenseBoneHu, 1.3696666666666666},
        {-699,           0.30099999999999999},
        {99,             1.0990000000000002},
        {101,            1.1003333333333334},
    };
    for (const auto& c : cases) {
        EXPECT_DOUBLE_EQ(SlabPhantom::redOfHu(c.hu), c.red) << "HU " << c.hu;
        EXPECT_DOUBLE_EQ(SlabPhantom::redOfHu(c.hu), refRed(c.hu)) << "HU " << c.hu;
    }
    // And a stack of them integrates to the WEL the reference predicts for it.
    const std::vector<SlabLayer> stack{{50.0, kAnatomyLungHu}, {25.0, kAnatomyRibHu},
                                       {10.0, kAnatomyDenseBoneHu}};
    EXPECT_NEAR(SlabPhantom::waterEquivalentDepth(stack, 85.0),
                50.0 * refRed(kAnatomyLungHu) + 25.0 * refRed(kAnatomyRibHu) +
                    10.0 * refRed(kAnatomyDenseBoneHu), 1e-12);
}

// Layer-HU-vs-expected-WEL: the WEL curve the harness reports for an anatomy-HU phantom must equal
// a voxel-by-voxel sum of the layer HU densities computed independently of both the harness maths and
// the engine's curve. This checks the harness's OWN arithmetic at HU it previously could not build;
// it says nothing about whether those densities are right.
TEST_F(SlabBenchmark, AnatomySlabWelMatchesLayerHuSum) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    expectWelCurveMatchesLayerHu(g_runs->anatomy);
    // The knot-based cases must satisfy the same identity, or the reference is doing nothing.
    expectWelCurveMatchesLayerHu(g_runs->lung);
    expectWelCurveMatchesLayerHu(g_runs->bone);
    // And on a grid the result had to CARRY rather than default to: `expectWelCurveMatchesLayerHu`
    // asserts the resolution it sums voxels at is the one the phantom was built on, so a result
    // whose `resolutionMm` was never set must fail there instead of silently checking 2.5.
    ASSERT_NE(g_runs->anatomyCoarse.resolutionMm, kSlabDefaultResolutionMm)
        << "compute() no longer reports the resolution it built the CT on";
    expectWelCurveMatchesLayerHu(g_runs->anatomyCoarse, 5.0);
}

// The anatomy phantom must reach the engine (a silently-uniform CT would make the test above
// vacuous), must behave in the physically correct direction distal to it, and must stay inside the
// same scatter-free tripwire the knot cases use. The last of these is a consistency check on the
// harness at these HU - NOT a claim that HU -812 -> RED 0.1884 is a correct density (status of the
// curve: docs/core.md, "HU -> Electron Density Conversion").
TEST_F(SlabBenchmark, AnatomySlabIsExpressibleAndSelfConsistent) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#endif
    printComparison("anatomy", g_runs->anatomyVsWater);
    const auto& c = g_runs->anatomyVsWater;
    const auto& r = g_runs->anatomy;

    // The three anatomy layers really are in the CT the engine consumed: the central axis dose
    // distal to the stack differs from water, and is untouched upstream of the first interface.
    EXPECT_NE(pddAt(r, 250.0), pddAt(g_runs->water, 250.0));
    EXPECT_DOUBLE_EQ(pddAt(r, 50.0), pddAt(g_runs->water, 50.0));

    // WEL bookkeeping the harness can be held to exactly: 50 mm at HU -812, 25 mm at HU 243 and
    // 10 mm at HU 909 replace 85 mm of water.
    const double expectWel = 50.0 * refRed(kAnatomyLungHu) + 25.0 * refRed(kAnatomyRibHu) +
                             10.0 * refRed(kAnatomyDenseBoneHu);
    EXPECT_NEAR(c.expectedWelShiftMm, expectWel - 85.0, 1e-9);
    EXPECT_LT(c.expectedWelShiftMm, 0.0) << "the stack is net less dense than water";

    // Same structural tripwire as the knot slabs: with the correct inverse-square factor divided
    // out, a depth-only model must sit on the water curve at the same WEL.
    EXPECT_LE(c.maxScatterFreeDeviation, 1e-4)
        << "harness/WEL inconsistency at anatomy HU, or the model gained interface response";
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
