#include <gtest/gtest.h>
#include "validation/WaterPhantom.hpp"
#include <algorithm>

namespace optirad::tests {

namespace {

// Golden-anchor PDDs in % of dmax, captured from the validated CUDA direct-dose output
// (WaterPhantom default config: 100 mm field, SSD 90 cm, 2.5 mm grid, uniform fluence,
// b75a8d1+M5). Re-baseline ONLY with physics sign-off.
#define PDD_GOLDEN_50  83.5772
#define PDD_GOLDEN_100 63.8177
#define PDD_GOLDEN_150 48.4354
#define PDD_GOLDEN_200 36.6492
#define PDD_GOLDEN_300 20.9101

// Computed once for all tests (matrix-free model at the default 1.5 mm fluence pixel).
// The harness runs the production pipeline (Auto backend), which is CUDA-required; every test
// skips cleanly when the build has no CUDA backend.
class WaterPhantomBenchmark : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
#ifdef OPTIRAD_HAS_CUDA
        WaterPhantomConfig cfg;
        cfg.computeDirect = true;  // also exercise the CUDA direct path (golden anchor below)
        result = new WaterPhantomResult(WaterPhantom::compute(cfg));
#endif
    }
    static void TearDownTestSuite() { delete result; result = nullptr; }

    static WaterPhantomResult* result;
};
WaterPhantomResult* WaterPhantomBenchmark::result = nullptr;

// Positive x position where the profile at height y falls through 50 % of its central value.
double rightEdge(const DoseMatrix& dose, double y) {
    const auto p = sampleProfileX(dose, y, 0, 0, 120, 0.25);
    const double half = 0.5 * p.dose.front();
    for (size_t i = 0; i < p.dose.size(); ++i)
        if (p.dose[i] < half) return p.position[i];
    return p.position.back();
}

} // namespace

// Published 6 MV, 10x10 cm2 values (BJR Suppl. 25; TRS-398 tables): PDD(10 cm) ~ 66-67 %, PDD(20 cm) ~ 38-39 %
// at SSD 100 cm. The phantom uses SSD 90 cm, which lowers the PDDs by about 1 point; tolerances are generous.
TEST_F(WaterPhantomBenchmark, DepthDoseMatchesPublished6MVRange) {
#ifndef OPTIRAD_HAS_CUDA
        GTEST_SKIP() << "CUDA backend not compiled (the phantom harness runs the production "
                        "matrix-free pipeline, which requires CUDA)";
#endif
    const auto c = sampleDepthDose(*result->dose, 0, 0, result->surfaceY, result->surfaceY + 300.0, 1.0);
    const auto it = std::max_element(c.dose.begin(), c.dose.end());
    const double dmaxDepth = c.position[it - c.dose.begin()] - result->surfaceY;

    EXPECT_GE(dmaxDepth, 10.0);
    EXPECT_LE(dmaxDepth, 20.0);
    EXPECT_NEAR(100.0 * c.dose[100] / *it, 65.0, 3.0);
    EXPECT_NEAR(100.0 * c.dose[200] / *it, 37.0, 3.0);
}

// Golden anchor for the CUDA direct-dose path (M5 removed the CPU ray-deposition reference, so
// CUDA-vs-CUDA self-comparison alone could drift silently). These central-axis PDDs were captured
// from the validated CUDA output at b75a8d1+M5 (100 mm square field, SSD 90 cm, 2.5 mm grid,
// uniform fluence, CudaDirectDose gather). Re-baseline ONLY with physics sign-off.
TEST_F(WaterPhantomBenchmark, DirectDoseCentralAxisPddGoldenAnchor) {
#ifndef OPTIRAD_HAS_CUDA
        GTEST_SKIP() << "CUDA backend not compiled (the phantom harness runs the production "
                        "matrix-free pipeline, which requires CUDA)";
#endif
    ASSERT_EQ(result->directDoses.size(), 1u);
    const auto c = sampleDepthDose(*result->directDoses[0], 0, 0, result->surfaceY,
                                   result->surfaceY + 300.0, 1.0);
    ASSERT_EQ(c.dose.size(), 301u);
    const auto it = std::max_element(c.dose.begin(), c.dose.end());
    const double dmax = *it;
    ASSERT_GT(dmax, 0.0);
    // PDD in % of dmax at 5/10/15/20/30 cm depth.
    const double pdd[5] = {100.0 * c.dose[50] / dmax, 100.0 * c.dose[100] / dmax,
                           100.0 * c.dose[150] / dmax, 100.0 * c.dose[200] / dmax,
                           100.0 * c.dose[300] / dmax};
    const double golden[5] = {PDD_GOLDEN_50, PDD_GOLDEN_100, PDD_GOLDEN_150, PDD_GOLDEN_200, PDD_GOLDEN_300};
    for (int i = 0; i < 5; ++i)
        EXPECT_NEAR(pdd[i], golden[i], 1e-4 * golden[i]) << "depth index " << (i == 4 ? 300 : (i + 1) * 50);
}

// Regression baseline (NOT an independent physics verification) for the matrix-free gather dose at
// the 0.5 mm fluence pixel (GUI minimum / fine-grid anchor: 100 mm square field, SSD 90 cm,
// 2.5 mm dose grid, uniform fluence; only fluencePixelMm differs from the coarse anchor
// WaterPhantomBenchmark.DirectDoseCentralAxisPddGoldenAnchor, which runs at the default 1.5 mm
// fluence pixel). These values were captured from this tree at fff9c9d + the uncommitted hygiene
// sweep and are reproduced bit-identically across repeated runs, so the test LOCKS IN current
// behaviour rather than verifying it: it catches drift, it cannot prove the 0.5 mm path correct.
// The physics guard here is the cross-check against that same coarse anchor
// (PDD_GOLDEN_* / DirectDoseCentralAxisPddGoldenAnchor), which the values sit within 0.09 % of
// (same physics, finer discretisation); that agreement, not this table, is the evidence.
// Re-baseline ONLY with physics sign-off.
#define PDD_GOLDEN_FINE_50  83.588702
#define PDD_GOLDEN_FINE_100 63.837257
#define PDD_GOLDEN_FINE_150 48.457485
#define PDD_GOLDEN_FINE_200 36.670764
#define PDD_GOLDEN_FINE_300 20.927185

// Pins the 0.5 mm fluence-pixel path absolutely: DirectDoseTest.MatchesMatrixFreeDose only compares
// it to the direct re-trace within 1e-2 of max, so a drift of both together would be invisible there.
TEST(WaterPhantomFinePixel, CentralAxisPddGoldenAnchor) {
#ifndef OPTIRAD_HAS_CUDA
        GTEST_SKIP() << "CUDA backend not compiled (the phantom harness runs the production "
                        "matrix-free pipeline, which requires CUDA)";
#endif
    WaterPhantomConfig cfg;
    cfg.fluencePixelMm = 0.5;  // GUI minimum / fine-grid anchor; field and SSD as in the coarse anchor
    const auto r = WaterPhantom::compute(cfg);
    ASSERT_TRUE(r.doseHasAllRows);
    const auto c = sampleDepthDose(*r.dose, 0, 0, r.surfaceY, r.surfaceY + 300.0, 1.0);
    ASSERT_EQ(c.dose.size(), 301u);
    const auto it = std::max_element(c.dose.begin(), c.dose.end());
    const double dmax = *it;
    ASSERT_GT(dmax, 0.0);
    // PDD in % of dmax at 5/10/15/20/30 cm depth.
    const double pdd[5] = {100.0 * c.dose[50] / dmax, 100.0 * c.dose[100] / dmax,
                           100.0 * c.dose[150] / dmax, 100.0 * c.dose[200] / dmax,
                           100.0 * c.dose[300] / dmax};
    const double golden[5] = {PDD_GOLDEN_FINE_50, PDD_GOLDEN_FINE_100, PDD_GOLDEN_FINE_150,
                              PDD_GOLDEN_FINE_200, PDD_GOLDEN_FINE_300};
    for (int i = 0; i < 5; ++i)
        EXPECT_NEAR(pdd[i], golden[i], 1e-4 * golden[i]) << "depth index " << (i == 4 ? 300 : (i + 1) * 50);
    // Same physics as the coarse anchor (PDD_GOLDEN_*): the finer fluence pixel must not move the
    // PDD by ~1 %.
    const double coarse[5] = {PDD_GOLDEN_50, PDD_GOLDEN_100, PDD_GOLDEN_150, PDD_GOLDEN_200, PDD_GOLDEN_300};
    for (int i = 0; i < 5; ++i)
        EXPECT_NEAR(pdd[i], coarse[i], 1e-2 * coarse[i]) << "depth index " << (i == 4 ? 300 : (i + 1) * 50);
}

// The bixel grid extends the 10 cm target by the STF margin, so the 50 % edge sits slightly outside +-50 mm.
TEST_F(WaterPhantomBenchmark, ProfileEdgesAreSymmetricAndNearFieldBorder) {
#ifndef OPTIRAD_HAS_CUDA
        GTEST_SKIP() << "CUDA backend not compiled (the phantom harness runs the production "
                        "matrix-free pipeline, which requires CUDA)";
#endif
    const auto p = sampleProfileX(*result->dose, 0.0, 0, -100, 100, 0.5);
    const double central = p.dose[p.dose.size() / 2];

    double left = 0.0, right = 0.0;
    for (size_t i = 0; i < p.dose.size(); ++i)
        if (p.dose[i] >= 0.5 * central) { left = p.position[i]; break; }
    for (size_t i = p.dose.size(); i-- > 0;)
        if (p.dose[i] >= 0.5 * central) { right = p.position[i]; break; }

    EXPECT_NEAR(left + right, 0.0, 3.0);
    EXPECT_GT(right, 48.0);
    EXPECT_LT(right, 65.0);
}

// Regression: off-axis bixels once stayed parallel to the beam axis instead of diverging from the source.
TEST_F(WaterPhantomBenchmark, FieldDivergesWithDepth) {
#ifndef OPTIRAD_HAS_CUDA
        GTEST_SKIP() << "CUDA backend not compiled (the phantom harness runs the production "
                        "matrix-free pipeline, which requires CUDA)";
#endif
    const double shallow = rightEdge(*result->dose, -50.0);  // 50 mm deep, beam magnification (1000-50)/1000
    const double deep    = rightEdge(*result->dose, 100.0);  // 200 mm deep, magnification 1.10
    EXPECT_NEAR(deep / shallow, 1.10 / 0.95, 0.05);
}

} // namespace optirad::tests

namespace optirad::tests {

namespace {

WaterPhantomConfig smallConfig() {
    WaterPhantomConfig c;
    c.resolutionMm = 5.0;
    c.bixelWidthMm = 5.0;
    c.fieldSizeMm = 40.0;
    c.lateralHalfSizeMm = 60.0;
    c.depthMm = 150.0;
    c.computeDirect = true;
    return c;
}

} // namespace

// The matrix-free gather dose must match the direct ray re-trace of the same weights; the
// residual is the pixel discretisation of the fluence image (0.5 mm pixel: sub-percent).
TEST(DirectDoseTest, MatchesMatrixFreeDose) {
#ifndef OPTIRAD_HAS_CUDA
        GTEST_SKIP() << "CUDA backend not compiled (the phantom harness runs the production "
                        "matrix-free pipeline, which requires CUDA)";
#endif
    auto cfg = smallConfig();
    cfg.fluencePixelMm = 0.5;
    const auto r = WaterPhantom::compute(cfg);
    ASSERT_TRUE(r.doseHasAllRows);
    ASSERT_EQ(r.directDoses.size(), 1u);
    const auto& a = *r.doses[0];
    const auto& b = *r.directDoses[0];
    ASSERT_EQ(a.size(), b.size());
    const double max = a.getMax();
    ASSERT_GT(max, 0.0);
    for (size_t i = 0; i < a.size(); ++i) EXPECT_NEAR(a.data()[i], b.data()[i], 1e-2 * max);
}

// Skipping the body drops model rows, but the direct dose still covers the whole phantom.
TEST(DirectDoseTest, ExternalSkippedInModelButNotInDirectDose) {
#ifndef OPTIRAD_HAS_CUDA
        GTEST_SKIP() << "CUDA backend not compiled (the phantom harness runs the production "
                        "matrix-free pipeline, which requires CUDA)";
#endif
    auto cfg = smallConfig();
    cfg.fluencePixelMm = 0.5;  // direct-vs-gather comparison is limited by the pixel discretisation
    cfg.excludeExternal = true;
    const auto restricted = WaterPhantom::compute(cfg);
    cfg.excludeExternal = false;
    const auto full = WaterPhantom::compute(cfg);

    EXPECT_FALSE(restricted.doseHasAllRows);
    EXPECT_LT(restricted.modelMemoryBytes, full.modelMemoryBytes);

    // Direct dose does not depend on the model's row restriction.
    const auto& d = *restricted.directDoses[0];
    const auto& f = *full.doses[0];
    const double max = f.getMax();
    for (size_t i = 0; i < f.size(); ++i) EXPECT_NEAR(d.data()[i], f.data()[i], 1e-2 * max);

    // Where the restricted model has rows, it agrees with the full one (same discretisation: exact).
    const auto& r = *restricted.doses[0];
    size_t covered = 0;
    for (size_t i = 0; i < r.size(); ++i)
        if (r.data()[i] > 0.0) { ++covered; EXPECT_NEAR(r.data()[i], f.data()[i], 1e-5 * max); }
    EXPECT_GT(covered, 0u);
    EXPECT_LT(covered, f.size());
}

} // namespace optirad::tests
