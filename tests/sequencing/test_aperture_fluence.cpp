#include <gtest/gtest.h>
#include "sequencing/ApertureFluence.hpp"
#include "core/Beam.hpp"
#include "core/Aperture.hpp"

#include <algorithm>
#include <cmath>

using namespace optirad;

// ─────────────────────── Helpers ───────────────────────

// Rectangular grid of `cols` x `rows` bixels of width `bw`, centred on the origin in BEV x/z.
static Beam makeBeam(int cols, int rows, double bw)
{
    Beam beam;
    beam.setBixelWidth(bw);
    for (int r = 0; r < rows; ++r)
        for (int c = 0; c < cols; ++c) {
            Ray ray;
            ray.setRayPosBev(Vec3{(c - (cols - 1) / 2.0) * bw, 0.0, (r - (rows - 1) / 2.0) * bw});
            beam.addRay(ray);
        }
    return beam;
}

static Aperture apertureWith(std::vector<double> a, std::vector<double> b)
{
    Aperture ap;
    ap.bankA = std::move(a);
    ap.bankB = std::move(b);
    return ap;
}

// ═══════════════════════════════════════════════════════════════
//  Leaf transmission: effectiveOpen = T + open * (1 - T)
// ═══════════════════════════════════════════════════════════════

// (a) A fully closed aperture passes exactly T.
TEST(ApertureFluenceTransmission, ClosedAperturePassesExactlyT)
{
    const double bw = 10.0, T = 0.018;
    const Beam beam = makeBeam(3, 1, bw);
    const std::vector<double> z = {-5.0, 5.0};
    const Aperture closed = apertureWith({0.0}, {0.0});

    for (double v : ApertureFluence::bixelOpenFractions(beam, closed, z, T))
        EXPECT_DOUBLE_EQ(v, T);
    // Static control point (no neighbours) uses the same model through the integrated path.
    for (double v : ApertureFluence::integratedOpenFractions(beam, nullptr, closed, nullptr, z, T))
        EXPECT_DOUBLE_EQ(v, T);
}

// (b) A fully open bixel passes 1.0 exactly: T + 1 * (1 - T) = 1.
TEST(ApertureFluenceTransmission, OpenAperturePassesOne)
{
    const double bw = 10.0, T = 0.018;
    const Beam beam = makeBeam(3, 1, bw);
    const std::vector<double> z = {-5.0, 5.0};
    const Aperture open = apertureWith({-15.0}, {15.0});  // covers all three bixels

    for (double v : ApertureFluence::bixelOpenFractions(beam, open, z, T))
        EXPECT_DOUBLE_EQ(v, 1.0);
    for (double v : ApertureFluence::integratedOpenFractions(beam, nullptr, open, nullptr, z, T))
        EXPECT_DOUBLE_EQ(v, 1.0);
}

// (c) Partially open bixels follow T + f * (1 - T) with the hand-computed geometric fraction f.
TEST(ApertureFluenceTransmission, PartialBixelsFollowLinearModel)
{
    const double bw = 10.0, T = 0.018;
    const Beam beam = makeBeam(3, 1, bw);              // bixel centres x = -10, 0, 10; z = 0
    const std::vector<double> z = {-5.0, 5.0};         // one leaf pair covering the row
    const Aperture a = apertureWith({-5.0}, {10.0});   // geometric fractions: 0, 1, 0.5

    const auto f = ApertureFluence::bixelOpenFractions(beam, a, z, T);
    ASSERT_EQ(f.size(), 3u);
    EXPECT_DOUBLE_EQ(f[0], T + 0.0 * (1.0 - T));       // = T
    EXPECT_DOUBLE_EQ(f[1], T + 1.0 * (1.0 - T));       // = 1
    EXPECT_NEAR(f[2], T + 0.5 * (1.0 - T), 1e-12);     // = 0.509
    EXPECT_NEAR(f[2], 0.509, 1e-12);

    // A bixel split across leaf pairs averages the geometric fractions first, then applies T once:
    // one bixel at the origin, lower pair fully open, upper pair closed -> f = 0.5.
    const Beam single = makeBeam(1, 1, bw);
    const std::vector<double> zTwo = {-5.0, 0.0, 5.0};
    const Aperture split = apertureWith({-5.0, 0.0}, {5.0, 0.0});
    const auto fs = ApertureFluence::bixelOpenFractions(single, split, zTwo, T);
    ASSERT_EQ(fs.size(), 1u);
    EXPECT_NEAR(fs[0], T + 0.5 * (1.0 - T), 1e-12);

    // Integrated (moving-leaf) path: the transmission model applies to the time-averaged geometric
    // fraction. Verify against the T = 0 result of the same moving aperture (right tip sweeps
    // -15 -> 0 -> 15 through the slice, previous -15, current 0, next 15).
    const Aperture previous = apertureWith({-20.0}, {-15.0});
    const Aperture current = apertureWith({-20.0}, {0.0});
    const Aperture next = apertureWith({-20.0}, {15.0});
    const double geometric =
        ApertureFluence::integratedOpenFractions(single, &previous, current, &next, z)[0];
    const double withT =
        ApertureFluence::integratedOpenFractions(single, &previous, current, &next, z, T)[0];
    EXPECT_NEAR(withT, T + geometric * (1.0 - T), 1e-12);
    EXPECT_GT(withT, geometric);   // transmission only ever adds fluence
}

// (d) T = 0 reproduces the geometric fractions bitwise (regression guard).
TEST(ApertureFluenceTransmission, ZeroTransmissionIsBitwiseGeometric)
{
    const double bw = 4.0;
    const Beam beam = makeBeam(5, 2, bw);
    const std::vector<double> z = {-4.0, 0.0, 4.0};
    const Aperture previous = apertureWith({-7.3, -3.9}, {-1.1, 2.4});
    const Aperture current = apertureWith({-4.2, -6.1}, {3.3, 5.2});
    const Aperture next = apertureWith({-0.7, -2.2}, {7.7, 6.1});

    const auto staticDefault = ApertureFluence::bixelOpenFractions(beam, current, z);
    const auto staticZero = ApertureFluence::bixelOpenFractions(beam, current, z, 0.0);
    ASSERT_EQ(staticDefault.size(), staticZero.size());
    for (size_t r = 0; r < staticDefault.size(); ++r) EXPECT_EQ(staticDefault[r], staticZero[r]);

    const auto integratedDefault =
        ApertureFluence::integratedOpenFractions(beam, &previous, current, &next, z);
    const auto integratedZero =
        ApertureFluence::integratedOpenFractions(beam, &previous, current, &next, z, 0.0);
    ASSERT_EQ(integratedDefault.size(), integratedZero.size());
    for (size_t r = 0; r < integratedDefault.size(); ++r) EXPECT_EQ(integratedDefault[r], integratedZero[r]);

    // The static aperture with no neighbours is the same map through the integrated path.
    const auto integratedStatic =
        ApertureFluence::integratedOpenFractions(beam, nullptr, current, nullptr, z, 0.0);
    for (size_t r = 0; r < staticZero.size(); ++r) EXPECT_EQ(integratedStatic[r], staticZero[r]);
}

// (e) The tip gradient is the derivative of the transmission-aware forward model:
//     d(T + f(1-T))/d(tip) = (1 - T) * df/d(tip). Checked by central finite differences.
TEST(ApertureFluenceTransmission, IntegratedTipGradientMatchesTransmissionAwareFiniteDifferences)
{
    const double bw = 4.0, T = 0.018;
    const Beam beam = makeBeam(5, 2, bw);
    const std::vector<double> z = {-4.0, 0.0, 4.0};
    const Aperture previous = apertureWith({-7.3, -3.9}, {-1.1, 2.4});
    const Aperture current = apertureWith({-4.2, -6.1}, {3.3, 5.2});
    const Aperture next = apertureWith({-0.7, -2.2}, {7.7, 6.1});

    std::vector<double> weight(beam.getNumOfRays());
    for (size_t r = 0; r < weight.size(); ++r) weight[r] = 1.0 + 0.37 * static_cast<double>(r % 4);

    auto objective = [&](const Aperture& p, const Aperture& c, const Aperture& n) {
        const auto open = ApertureFluence::integratedOpenFractions(beam, &p, c, &n, z, T);
        double value = 0.0;
        for (size_t r = 0; r < open.size(); ++r) value += weight[r] * open[r];
        return value;
    };

    Aperture gp, gc, gn;
    for (auto* g : {&gp, &gc, &gn}) { g->bankA.assign(2, 0.0); g->bankB.assign(2, 0.0); }
    ApertureFluence::accumulateIntegratedTipGradient(beam, &previous, current, &next, z, weight,
                                                     &gp, gc, &gn, T);

    const double h = 1e-5;
    for (size_t pair = 0; pair < 2; ++pair) {
        for (int which = 0; which < 3; ++which) {
            for (int bank = 0; bank < 2; ++bank) {
                auto shifted = [&](double delta) {
                    Aperture p = previous, c = current, n = next;
                    Aperture& target = which == 0 ? p : (which == 1 ? c : n);
                    (bank == 0 ? target.bankA : target.bankB)[pair] += delta;
                    return objective(p, c, n);
                };
                const double numeric = (shifted(h) - shifted(-h)) / (2.0 * h);
                const Aperture& g = which == 0 ? gp : (which == 1 ? gc : gn);
                const double analytic = (bank == 0 ? g.bankA : g.bankB)[pair];
                EXPECT_NEAR(analytic, numeric, 1e-6)
                    << "pair " << pair << " cp " << which << " bank " << bank;
            }
        }
    }

    // The transmission-aware gradient is exactly (1 - T) times the T = 0 gradient.
    Aperture gp0, gc0, gn0;
    for (auto* g : {&gp0, &gc0, &gn0}) { g->bankA.assign(2, 0.0); g->bankB.assign(2, 0.0); }
    ApertureFluence::accumulateIntegratedTipGradient(beam, &previous, current, &next, z, weight,
                                                    &gp0, gc0, &gn0, 0.0);
    for (size_t pair = 0; pair < 2; ++pair) {
        EXPECT_DOUBLE_EQ(gc.bankA[pair], (1.0 - T) * gc0.bankA[pair]);
        EXPECT_DOUBLE_EQ(gc.bankB[pair], (1.0 - T) * gc0.bankB[pair]);
        EXPECT_DOUBLE_EQ(gp.bankA[pair], (1.0 - T) * gp0.bankA[pair]);
        EXPECT_DOUBLE_EQ(gn.bankB[pair], (1.0 - T) * gn0.bankB[pair]);
    }
}

// The static (--no-icm) tip gradient in ArcPipeline::refineLeaves is an inline loop, not a function, so it
// cannot be called directly. What it *does* is scale every geometric tip gradient by (1 - T); this checks
// that the scale is the true derivative of the static forward model by comparing finite differences of
// bixelOpenFractions at T against those at T = 0. Any component whose bixel is fully open or fully closed
// has a zero derivative on both sides and is skipped.
TEST(ApertureFluenceTransmission, StaticTipGradientScaleIsTheDerivativeOfTheForwardModel)
{
    const double bw = 4.0;
    const Beam beam = makeBeam(5, 2, bw);
    const std::vector<double> z = {-4.0, 0.0, 4.0};
    // Partially open tips so several bixels have 0 < f < 1 and a non-zero derivative.
    const Aperture current = apertureWith({-4.2, -6.1}, {3.3, 5.2});

    std::vector<double> weight(beam.getNumOfRays());
    for (size_t r = 0; r < weight.size(); ++r) weight[r] = 1.0 + 0.37 * static_cast<double>(r % 4);

    auto objective = [&](const Aperture& c, double T) {
        const auto open = ApertureFluence::bixelOpenFractions(beam, c, z, T);
        double value = 0.0;
        for (size_t r = 0; r < open.size(); ++r) value += weight[r] * open[r];
        return value;
    };

    const double h = 1e-5;
    int checked = 0;
    for (double T : {0.018, 0.5}) {
        for (size_t pair = 0; pair < 2; ++pair) {
            for (int bank = 0; bank < 2; ++bank) {
                auto shifted = [&](double delta, double transmission) {
                    Aperture c = current;
                    (bank == 0 ? c.bankA : c.bankB)[pair] += delta;
                    return objective(c, transmission);
                };
                const double numericAtT = (shifted(h, T) - shifted(-h, T)) / (2.0 * h);
                const double numericAt0 = (shifted(h, 0.0) - shifted(-h, 0.0)) / (2.0 * h);
                if (std::fabs(numericAt0) < 1e-6) continue;   // no geometric sensitivity here
                ++checked;
                // The inline loop's scale factor: d(T + f(1-T))/d(tip) must be (1 - T) * df/d(tip).
                EXPECT_NEAR(numericAtT, (1.0 - T) * numericAt0, 1e-6 * std::fabs(numericAt0) + 1e-9)
                    << "T = " << T << " pair " << pair << " bank " << bank;
            }
        }
    }
    EXPECT_GT(checked, 2) << "geometry produced too few sensitive components to be a meaningful check";
}
