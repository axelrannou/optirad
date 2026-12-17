#include <gtest/gtest.h>

#include "core/PatientData.hpp"
#include "core/HuToRedCurve.hpp"
#include "core/Machine.hpp"
#include "geometry/Grid.hpp"
#include "geometry/Volume.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <vector>

namespace optirad::tests {

namespace {

// Builds a 1D patient whose CT holds the given HU values and returns the converted ED.
std::vector<double> convert(const std::vector<int16_t>& hu) {
    const size_t n = hu.size();
    Grid grid;
    grid.setDimensions(n, 1, 1);
    grid.setSpacing(1.0, 1.0, 1.0);
    grid.setOrigin(Vec3{0.0, 0.0, 0.0});

    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    std::copy(hu.begin(), hu.end(), ct->data());

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED();
    EXPECT_TRUE(patient.getEDVolume() != nullptr);
    std::vector<double> ed(patient.getEDVolume()->data(),
                           patient.getEDVolume()->data() + n);
    return ed;
}

// ED value for a single HU (convenience wrapper).
double edFor(int16_t hu) { return convert({hu})[0]; }

// HLUT knots implemented in convertHUtoED(). The lung/fat/soft-tissue segments keep the old
// physical 1 + HU/1000 ramp; only the air floor (0.001 instead of 0) and the bone segment
// (HU 100 -> 1.100 up to HU 1000 -> 1.400, clamped above; Schneider et al., Phys. Med. Biol.
// 41:111, 1996) differ from the previous mapping. Kept here independently of the source so a
// change to the table must be a deliberate edit in two places.
//
// WHAT NO TEST HERE CAN PROVE: that the curve is right. The dose-vs-vendor comparisons this
// repository has - `EffectiveOutputCalibration`'s MAD against an imported RTDOSE, and
// `GammaAnalysis` against a vendor RTDOSE - cannot validate a density curve: a missing interface
// response and a wrong density both move those same numbers, so agreement identifies neither. Status
// of the curve itself: docs/core.md, "HU -> Electron Density Conversion".
constexpr int kKnotHu[] = {-1000, -700, 0, 100, 1000};
constexpr double kKnotEd[] = {0.001, 0.300, 1.000, 1.100, 1.400};
constexpr int kNumKnots = 5;

// Piecewise-linear interpolation over the knot table (independent reference implementation).
double refEd(int hu) {
    if (hu <= kKnotHu[0]) return kKnotEd[0];
    if (hu >= kKnotHu[kNumKnots - 1]) return kKnotEd[kNumKnots - 1];
    int k = 0;
    while (k + 1 < kNumKnots && hu > kKnotHu[k + 1]) ++k;
    return kKnotEd[k] + (kKnotEd[k + 1] - kKnotEd[k]) *
           (hu - kKnotHu[k]) / double(kKnotHu[k + 1] - kKnotHu[k]);
}

// The old (pre-fix) mapping, kept here so the tests can pin exactly which bands are allowed
// to change: everything except the air floor and the bone band must stay unchanged within
// 1e-12 (the LUT's interpolation differs from the old branch arithmetic by up to ~2 ULP).
double oldEd(int hu) {
    if (hu <= -1000) return 0.0;
    if (hu <= 0) return 1.0 + hu / 1000.0;
    if (hu <= 100) return 1.0 + hu * 0.001;
    return 1.1 + (hu - 100) * 0.0005;
}

} // namespace

// Water must map to exactly 1.000 - the golden water-phantom PDD anchors are computed on
// HU-0 CTs and must not move with any calibration change.
TEST(HuToEdTest, WaterIsExactlyOne) {
    EXPECT_EQ(edFor(0), 1.0);
}

// Air must have a strictly positive floor, not zero (the old mapping gave ED 0.0 exactly).
TEST(HuToEdTest, AirFloorIsStrictlyPositive) {
    const double air = edFor(-1000);
    EXPECT_GT(air, 0.0);
    EXPECT_DOUBLE_EQ(air, 0.001);
    // Below -1000 the floor applies unchanged (clamped, never negative).
    EXPECT_DOUBLE_EQ(edFor(-32768), air);
    EXPECT_DOUBLE_EQ(edFor(-2000), air);
}

// The near-air / lung band must keep the physical 1 + HU/1000 density ramp. A regression here
// (e.g. a lung-valued knot near HU -1000) over-attenuates near-air voxels by up to 10x, and did
// break JOHN_DOE's agreement with its vendor RTDOSE in the first revision of this HLUT. That
// episode is not evidence the curve is correct - see the note at the top of this file.
TEST(HuToEdTest, LungBandKeepsPhysicalDensityRamp) {
    EXPECT_NEAR(edFor(-975), refEd(-975), 1e-12);  // ~0.026, NOT ~0.25
    EXPECT_LT(edFor(-975), 0.05);                   // near-air stays near-air
    EXPECT_NEAR(edFor(-900), refEd(-900), 1e-12);   // ~0.101
    EXPECT_NEAR(edFor(-800), refEd(-800), 1e-12);   // ~0.200
    EXPECT_NEAR(edFor(-750), refEd(-750), 1e-12);   // ~0.250
    EXPECT_DOUBLE_EQ(edFor(-700), 0.300);           // lung, same as the old map
    // -700..0 reproduces the old ramp exactly.
    EXPECT_DOUBLE_EQ(edFor(-500), 0.500);
    EXPECT_DOUBLE_EQ(edFor(-300), 0.700);
    EXPECT_DOUBLE_EQ(edFor(-100), 0.900);
}

// Cortical bone at HU 1000 must land in the physical RED range, not the old 1.55.
TEST(HuToEdTest, BoneAtThousandIsPhysical) {
    const double bone = edFor(1000);
    EXPECT_GE(bone, 1.30);
    EXPECT_LE(bone, 1.45);
    EXPECT_DOUBLE_EQ(bone, 1.400);
}

// The soft-tissue segment 0..100 must be unchanged from the old map (1 + 0.001*HU). The
// vendor-RTDOSE comparisons that historically used these values cannot validate them - see the
// note at the top of this file.
TEST(HuToEdTest, SoftTissueSegmentUnchanged) {
    EXPECT_DOUBLE_EQ(edFor(50), 1.050);
    EXPECT_DOUBLE_EQ(edFor(100), 1.100);
}

// The bone segment runs 1.100 (HU 100) -> 1.400 (HU 1000) and is clamped above: no
// open-ended 0.0005/HU extrapolation (the old map reached ~17.4 at the int16 maximum).
TEST(HuToEdTest, BoneSegmentCappedAndClamped) {
    EXPECT_NEAR(edFor(550), 1.250, 1e-12);
    EXPECT_DOUBLE_EQ(edFor(1000), 1.400);
    const double cap = edFor(1000);
    EXPECT_DOUBLE_EQ(edFor(1001), cap);
    EXPECT_DOUBLE_EQ(edFor(1500), cap);
    EXPECT_DOUBLE_EQ(edFor(3000), cap);
    EXPECT_DOUBLE_EQ(edFor(32767), cap);
    // The clamp also bounds the old map's runaway: RED stays <= 1.4 everywhere.
    EXPECT_LT(edFor(32767), oldEd(32767));
}

// Every HLUT knot must be reproduced exactly by the lookup.
TEST(HuToEdTest, KnotValuesExact) {
    for (int k = 0; k < kNumKnots; ++k) {
        EXPECT_DOUBLE_EQ(edFor(static_cast<int16_t>(kKnotHu[k])), kKnotEd[k])
            << "knot at HU " << kKnotHu[k];
    }
}

// Monotone non-decreasing across the whole int16_t domain, checked at 1 HU steps over the
// physically meaningful range (-1000..+3000) and at the extreme clamp values.
TEST(HuToEdTest, MonotoneNonDecreasing) {
    std::vector<int16_t> hus;
    hus.reserve(4003);
    hus.push_back(-32768);
    for (int hu = -1000; hu <= 3000; ++hu) hus.push_back(static_cast<int16_t>(hu));
    hus.push_back(32767);

    const auto ed = convert(hus);
    ASSERT_EQ(ed.size(), hus.size());
    for (size_t i = 1; i < ed.size(); ++i) {
        EXPECT_GE(ed[i], ed[i - 1]) << "decrease between HU " << hus[i - 1] << " and " << hus[i];
    }
}

// Continuity at every interior knot: the looked-up values at knot-1, knot and knot+1 must lie
// exactly on their own segment's line (deviation < 1e-12). Since both segment lines pass
// through the shared knot value, left and right limits meet with no jump. (A raw
// |ED(hu+1)-ED(hu)| bound cannot detect jumps here because every segment has non-zero slope;
// the interpolation error itself is the only tolerance that matters.)
TEST(HuToEdTest, ContinuousAtKnots) {
    auto segValue = [&](int k, int hu) {
        const double e0 = kKnotEd[k];
        const double e1 = kKnotEd[k + 1];
        const double h0 = kKnotHu[k];
        const double h1 = kKnotHu[k + 1];
        return e0 + (e1 - e0) * (hu - h0) / (h1 - h0);
    };
    for (int k = 1; k < kNumKnots - 1; ++k) {
        const int hu = kKnotHu[k];
        EXPECT_NEAR(edFor(static_cast<int16_t>(hu - 1)), segValue(k - 1, hu - 1), 1e-12)
            << "left limit at knot HU " << hu;
        EXPECT_NEAR(edFor(static_cast<int16_t>(hu)), segValue(k - 1, hu), 1e-12)
            << "left line meets lookup at knot HU " << hu;
        EXPECT_NEAR(edFor(static_cast<int16_t>(hu)), segValue(k, hu), 1e-12)
            << "right line meets lookup at knot HU " << hu;
        EXPECT_NEAR(edFor(static_cast<int16_t>(hu + 1)), segValue(k, hu + 1), 1e-12)
            << "right limit at knot HU " << hu;
    }
}

// Between knots the mapping is linear: the probes must give the segment's interpolated value
// (guards against a mis-indexed lookup table).
TEST(HuToEdTest, LinearBetweenKnots) {
    const int probes[] = {-999, -975, -850, -500, -200, -1, 50, 250, 550, 999};
    for (const int hu : probes) {
        EXPECT_NEAR(edFor(static_cast<int16_t>(hu)), refEd(hu), 1e-12) << "HU " << hu;
    }
}

// The mapping is strictly positive everywhere and bounded by the cap.
TEST(HuToEdTest, BoundedAndPositive) {
    std::vector<int16_t> hus;
    hus.push_back(-32768);
    for (int hu = -32761; hu <= 32760; hu += 7) hus.push_back(static_cast<int16_t>(hu));
    hus.push_back(32767);
    const auto ed = convert(hus);
    for (size_t i = 0; i < ed.size(); ++i) {
        EXPECT_GT(ed[i], 0.0) << "HU " << hus[i];
        EXPECT_LE(ed[i], 1.400) << "HU " << hus[i];
    }
}

// The fix is narrow by design: outside the air floor and the bone band (> HU 100), the new
// mapping must match the old one within 1e-12, so those bands stay exactly as they were when the
// JOHN_DOE vendor-RTDOSE comparison was made. That comparison could not validate the curve - a
// missing interface response and a wrong density move the same number (see the note at the top of
// this file) - so it is a history anchor, not a correctness claim. This is the regression guard for
// the whole edit.
TEST(HuToEdTest, UnchangedOutsideAirFloorAndBoneBands) {
    std::vector<int16_t> hus;
    for (int hu = -700; hu <= 100; ++hu) hus.push_back(static_cast<int16_t>(hu));
    const auto ed = convert(hus);
    ASSERT_EQ(ed.size(), hus.size());
    for (size_t i = 0; i < hus.size(); ++i) {
        EXPECT_NEAR(ed[i], oldEd(hus[i]), 1e-12) << "HU " << hus[i];
    }
    // In the near-air band the only difference from the old map is the 0.001 floor, so the
    // absolute deviation must stay at or below it everywhere below lung. Tolerance 1.1e-3
    // (not 1e-3) so the HU -1000 point - where the deviation equals the floor exactly -
    // passes with margin instead of sitting on the boundary.
    for (int hu = -1000; hu <= -700; ++hu) {
        EXPECT_NEAR(edFor(static_cast<int16_t>(hu)), oldEd(hu), 1.1e-3) << "HU " << hu;
    }
}

// The whole table, pinned bit for bit. Every other test here samples the curve; this one walks all
// 65,536 int16 values and requires the shipped lookup to equal an independent branch implementation
// EXACTLY - no tolerance, since both are pure double arithmetic over the same five knots and any
// difference at all means one of them stopped being the other. Its job is to make sure only the
// TABLE can ever drift, never the implementation: a reworked LUT fill, a changed evaluation order or
// a helper that quietly re-rounds must fail here rather than move a dose number.
TEST(HuToEdTest, FullTableMatchesIndependentBranchImplementationBitExactly) {
    const size_t n = 65536;
    std::vector<int16_t> hu(n);
    for (size_t i = 0; i < n; ++i) hu[i] = static_cast<int16_t>(static_cast<int>(i) - 32768);

    const auto ed = convert(hu);
    ASSERT_EQ(ed.size(), n);

    int differ = 0;
    int firstDiff = -1;
    for (size_t i = 0; i < n; ++i) {
        const double want = refEd(hu[i]);
        if (std::memcmp(&ed[i], &want, sizeof(double)) != 0) {
            if (firstDiff < 0) firstDiff = static_cast<int>(hu[i]);
            ++differ;
        }
    }
    EXPECT_EQ(differ, 0) << "first mismatch at HU " << firstDiff;

    // The single-HU query every caller outside the engine must go through is the same function the
    // table was built from, so it too is pinned bit-exactly.
    int queryDiff = 0;
    for (size_t i = 0; i < n; ++i) {
        const double q = PatientData::relativeElectronDensity(hu[i]);
        if (std::memcmp(&q, &ed[i], sizeof(double)) != 0) ++queryDiff;
    }
    EXPECT_EQ(queryDiff, 0) << "relativeElectronDensity() disagrees with convertHUtoED()'s table";
}

// The clamps, monotonicity and positivity, over every int16 value rather than a sample. The lower
// clamp is a whole band (-32768..-1000 all sit on the air floor) and the upper one is a band too
// (1000..32767 on the bone cap); both must be exact, not merely bounded.
TEST(HuToEdTest, FullTableClampsMonotoneAndStrictlyPositive) {
    const size_t n = 65536;
    std::vector<int16_t> hu(n);
    for (size_t i = 0; i < n; ++i) hu[i] = static_cast<int16_t>(static_cast<int>(i) - 32768);
    const auto ed = convert(hu);
    ASSERT_EQ(ed.size(), n);

    // Counted, not one EXPECT per HU: a broken clamp would otherwise emit ~200k failure records.
    int badClamp = 0, nonPositive = 0, decrease = 0;
    int firstBadClamp = -1, firstNonPositive = -1, firstDecrease = -1;
    for (size_t i = 0; i < n; ++i) {
        const int h = hu[i];
        if ((h <= -1000 && ed[i] != 0.001) || (h >= 1000 && ed[i] != 1.400)) {
            if (!badClamp) firstBadClamp = h;
            ++badClamp;
        }
        if (!(ed[i] > 0.0)) {
            if (!nonPositive) firstNonPositive = h;
            ++nonPositive;
        }
        if (i > 0 && !(ed[i] >= ed[i - 1])) {
            if (!decrease) firstDecrease = hu[i - 1];
            ++decrease;
        }
    }
    EXPECT_EQ(badClamp, 0) << "first wrong clamp at HU " << firstBadClamp;
    EXPECT_EQ(nonPositive, 0) << "first non-positive value at HU " << firstNonPositive;
    EXPECT_EQ(decrease, 0) << "first decrease above HU " << firstDecrease;
    // Endpoints, stated explicitly so a broken clamp cannot hide behind the loop bounds.
    EXPECT_DOUBLE_EQ(ed.front(), 0.001);
    EXPECT_DOUBLE_EQ(ed.back(), 1.400);
}

// The ED volume carries the CT grid and one value per voxel.
TEST(HuToEdTest, OutputGridMatchesInput) {
    Grid grid;
    grid.setDimensions(3, 2, 4);
    grid.setSpacing(2.0, 2.5, 3.0);
    grid.setOrigin(Vec3{-1.0, -2.0, -3.0});
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    std::fill(ct->data(), ct->data() + ct->size(), int16_t{-700});

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED();

    ASSERT_TRUE(patient.getEDVolume() != nullptr);
    EXPECT_EQ(patient.getEDVolume()->size(), 24u);
    EXPECT_EQ(patient.getEDVolume()->getGrid().getSpacing(), grid.getSpacing());
    for (size_t i = 0; i < patient.getEDVolume()->size(); ++i) {
        EXPECT_DOUBLE_EQ(patient.getEDVolume()->data()[i], 0.300);
    }
}

// Volumes above the 100k-voxel OpenMP threshold must produce results identical to the
// knot-table reference: the loop is embarrassingly parallel and the LUT is read-only, so any
// mismatch would indicate a race or index error. Exercises the parallel-for, which all the
// other tests (max 4003 voxels) leave switched off.
TEST(HuToEdTest, ParallelPathMatchesReferenceAboveThreshold) {
    const size_t n = 200000;  // > the 100000-voxel parallel threshold in convertHUtoED()
    std::vector<int16_t> hu(n);
    for (size_t i = 0; i < n; ++i) {
        // Deterministic mix across every segment, including both clamps.
        hu[i] = static_cast<int16_t>(-32768 + (i * 7919) % 65536);
    }
    const auto ed = convert(hu);
    ASSERT_EQ(ed.size(), n);
    for (size_t i = 0; i < n; ++i) {
        ASSERT_DOUBLE_EQ(ed[i], refEd(hu[i])) << "voxel " << i << " at HU " << hu[i];
    }
}

// The whole shipped table as one number. FullTableMatchesIndependentBranchImplementationBitExactly
// compares the table against a second implementation held in this file, which catches a change to
// the arithmetic but not a change to the knots that is made in both places at once, nor a change to
// the order the table is walked in. This hash is a single constant that any such change breaks, and
// it is the number quoted in docs/core.md, so a doc edit and a code edit have to agree.
TEST(HuToEdTest, FullTableHashesToThePinnedValue) {
    const size_t n = 65536;
    std::vector<int16_t> hu(n);
    for (size_t i = 0; i < n; ++i) hu[i] = static_cast<int16_t>(static_cast<int>(i) - 32768);
    const auto ed = convert(hu);
    ASSERT_EQ(ed.size(), n);

    // FNV-1a (64-bit) over the table's little-endian double bytes, in HU order.
    uint64_t hash = 14695981039346656037ull;   // FNV offset basis
    for (size_t i = 0; i < n; ++i) {
        const unsigned char* bytes = reinterpret_cast<const unsigned char*>(&ed[i]);
        for (size_t b = 0; b < sizeof(double); ++b) {
            hash ^= bytes[b];
            hash *= 1099511628211ull;         // FNV prime
        }
    }
    EXPECT_EQ(hash, 0x844c17b6f35ae0a4ull);
}

// ============================================================================
// Machine-overridable curve (HuToRedCurve)
// ============================================================================

namespace {

// The knots of a curve a machine file might carry: a stiffer bone end and a higher air floor, both
// inside the gate and both visibly different from the shipped mapping.
HuToRedCurve testCurve() {
    return HuToRedCurve::fromKnots({{-1000, 0.05}, {0, 1.0}, {1000, 1.6}});
}

} // namespace

// The shipped curve is what the type says it is, checked at the type rather than through the
// conversion path. If these five pairs move, the hash above moves too and the golden PDD anchors
// move with them; this test is what names the culprit.
TEST(HuToRedCurveTest, DefaultCurveCarriesTheShippedKnots) {
    const auto& knots = HuToRedCurve::defaultCurve().knots();
    ASSERT_EQ(knots.size(), 5u);
    for (int k = 0; k < kNumKnots; ++k) {
        EXPECT_EQ(knots[k].hu, kKnotHu[k]);
        EXPECT_DOUBLE_EQ(knots[k].red, kKnotEd[k]);
    }
}

// eval() must be the arithmetic the table was built with, not merely an algebraically equivalent
// one: the closed forms recorded in docs/core.md agree with this curve at all but 621 of the 65,536
// int16 values, so "same formula" is not a strong enough requirement to state.
TEST(HuToRedCurveTest, DefaultEvalMatchesTheTableBitExactly) {
    const size_t n = 65536;
    std::vector<int16_t> hu(n);
    for (size_t i = 0; i < n; ++i) hu[i] = static_cast<int16_t>(static_cast<int>(i) - 32768);
    const auto ed = convert(hu);

    int differ = 0;
    for (size_t i = 0; i < n; ++i) {
        const double e = HuToRedCurve::defaultCurve().eval(hu[i]);
        if (std::memcmp(&e, &ed[i], sizeof(double)) != 0) ++differ;
    }
    EXPECT_EQ(differ, 0);
}

// A curve passed to convertHUtoED() must be the one the volume is filled from, and the knots that
// differ from the shipped curve must be exactly the ones that differ. Compared against eval() of
// the same object rather than against a hand-written formula, because what is being pinned here is
// that the volume followed the curve, not what the curve's values are.
TEST(HuToRedCurveTest, ConvertUsesTheCurveItIsGiven) {
    const HuToRedCurve curve = testCurve();
    const size_t n = 65536;
    std::vector<int16_t> hu(n);
    for (size_t i = 0; i < n; ++i) hu[i] = static_cast<int16_t>(static_cast<int>(i) - 32768);

    Grid grid;
    grid.setDimensions(n, 1, 1);
    grid.setSpacing(1.0, 1.0, 1.0);
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    std::copy(hu.begin(), hu.end(), ct->data());

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED(curve);
    ASSERT_TRUE(patient.getEDVolume() != nullptr);

    int differ = 0, differsFromDefault = 0;
    for (size_t i = 0; i < n; ++i) {
        const double got = patient.getEDVolume()->data()[i];
        const double want = curve.eval(hu[i]);
        if (std::memcmp(&got, &want, sizeof(double)) != 0) ++differ;
        if (got != refEd(hu[i])) ++differsFromDefault;
    }
    EXPECT_EQ(differ, 0) << "the volume did not follow the curve it was given";
    EXPECT_GT(differsFromDefault, 0) << "the test curve must actually differ from the shipped one";
    EXPECT_TRUE(patient.electronDensityCurve() == curve);
}

// The default lookup table is a function-static shared by every call. If a machine curve were
// allowed to write into it, or to be served by it, the next patient converted with no argument
// would silently dose on the previous machine's density model.
TEST(HuToRedCurveTest, CustomCurveLeavesTheDefaultPathUntouched) {
    const size_t n = 4096;
    std::vector<int16_t> hu(n);
    for (size_t i = 0; i < n; ++i) hu[i] = static_cast<int16_t>(static_cast<int>(i) - 32768);

    Grid grid;
    grid.setDimensions(n, 1, 1);
    grid.setSpacing(1.0, 1.0, 1.0);
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    std::copy(hu.begin(), hu.end(), ct->data());

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED(testCurve());
    patient.convertHUtoED();   // back to the shipped curve, as an import would do

    int differ = 0;
    for (size_t i = 0; i < n; ++i) {
        const double got = patient.getEDVolume()->data()[i];
        const double want = refEd(hu[i]);
        if (std::memcmp(&got, &want, sizeof(double)) != 0) ++differ;
    }
    EXPECT_EQ(differ, 0) << "a machine curve leaked into the shipped table";
    EXPECT_TRUE(patient.electronDensityCurve() == HuToRedCurve::defaultCurve());
}

// The branch the dose engine depends on: a curve that matches the volume's must leave the buffer
// alone, and one that does not must refill it. Observed by planting a value neither curve could
// have produced and checking whether it survives - so the test fails if the no-op stops being a
// no-op, and fails if the refill stops happening, without recomputing either curve's values.
TEST(HuToRedCurveTest, ApplyCurveRefillsOnlyWhenTheCurveDiffers) {
    Grid grid;
    grid.setDimensions(8, 1, 1);
    grid.setSpacing(1.0, 1.0, 1.0);
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    std::fill(ct->data(), ct->data() + ct->size(), int16_t{0});

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED();

    double* ed = patient.getEDVolume()->data();
    const size_t n = patient.getEDVolume()->size();

    std::fill(ed, ed + n, -123.456);
    patient.applyElectronDensityCurve(HuToRedCurve::defaultCurve());
    for (size_t i = 0; i < n; ++i)
        EXPECT_DOUBLE_EQ(ed[i], -123.456) << "voxel " << i << ": a matching curve must not rewrite the volume";
    EXPECT_TRUE(patient.electronDensityCurve() == HuToRedCurve::defaultCurve());

    std::fill(ed, ed + n, -123.456);
    patient.applyElectronDensityCurve(testCurve());
    for (size_t i = 0; i < n; ++i)
        EXPECT_NE(ed[i], -123.456) << "voxel " << i << ": a differing curve must rewrite the volume";
    EXPECT_TRUE(patient.electronDensityCurve() == testCurve());
    EXPECT_DOUBLE_EQ(ed[0], 1.0);   // HU 0 is water on both curves; the refill happened, correctly

    // Going back must be a refill, not a no-op, and must not need convertHUtoED to be called again.
    patient.applyElectronDensityCurve(HuToRedCurve::defaultCurve());
    EXPECT_TRUE(patient.electronDensityCurve() == HuToRedCurve::defaultCurve());
    EXPECT_DOUBLE_EQ(ed[0], 1.0);
}

// A patient that never converted has nothing to align, and must not gain a volume from the attempt.
TEST(HuToRedCurveTest, ApplyCurveOnUnconvertedPatientIsInert) {
    Grid grid;
    grid.setDimensions(4, 1, 1);
    grid.setSpacing(1.0, 1, 1);
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.applyElectronDensityCurve(testCurve());
    EXPECT_EQ(patient.getEDVolume(), nullptr);
}

// The electron-density volume is derived from the CT, so replacing the CT must drop it. If it
// survives, the dose engine traces the NEW grid while reading densities laid out on the OLD one,
// and - when the machine carries the shipped curve - applyElectronDensityCurve() no-ops and never
// notices. Both cases are checked through the volume's own contents, not through a call count.
TEST(HuToRedCurveTest, ReplacingTheCTDropsTheDerivedEDVolume) {
    Grid grid;
    grid.setDimensions(8, 1, 1);
    grid.setSpacing(1.0, 1.0, 1.0);
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    std::fill(ct->data(), ct->data() + ct->size(), int16_t{0});

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED(testCurve());
    ASSERT_TRUE(patient.getEDVolume() != nullptr);

    Grid bigger;
    bigger.setDimensions(16, 1, 1);
    bigger.setSpacing(1.0, 1.0, 1.0);
    auto ct2 = std::make_unique<Volume<int16_t>>();
    ct2->setGrid(bigger);
    ct2->allocate();
    std::fill(ct2->data(), ct2->data() + ct2->size(), int16_t{0});
    patient.setCTVolume(std::move(ct2));

    EXPECT_EQ(patient.getEDVolume(), nullptr) << "an ED volume survived the CT it was derived from";
    EXPECT_TRUE(patient.electronDensityCurve() == HuToRedCurve::defaultCurve())
        << "the curve bookkeeping still claims a curve for a volume that is gone";

    // And the patient must be convertible again from the new CT, ending on the curve it is given.
    patient.convertHUtoED();
    ASSERT_TRUE(patient.getEDVolume() != nullptr);
    EXPECT_EQ(patient.getEDVolume()->size(), 16u);
    EXPECT_DOUBLE_EQ(patient.getEDVolume()->data()[15], 1.0);
}

// The guard that decides whether a refill may write in place compares the GRIDS. Equal voxel counts
// are not equal grids: 64x32x16 and 32x32x32 hold the same number of voxels, and a refill across
// them would write CT voxel i into a buffer whose voxel i is somewhere else entirely.
TEST(HuToRedCurveTest, ApplyCurveRefusesAGridThatIsNotTheCTs) {
    auto makeCT = [](std::array<size_t, 3> dims, double spacing, int16_t hu) {
        Grid g;
        g.setDimensions(dims[0], dims[1], dims[2]);
        g.setSpacing(spacing, spacing, spacing);
        g.setOrigin(Vec3{-0.5 * dims[0] * spacing, -0.5 * dims[1] * spacing, -0.5 * dims[2] * spacing});
        auto v = std::make_unique<Volume<int16_t>>();
        v->setGrid(g);
        v->allocate();
        std::fill(v->data(), v->data() + v->size(), hu);
        return v;
    };

    // Same voxel count, different dimensions.
    PatientData a;
    a.setCTVolume(makeCT({32, 32, 32}, 5.0, int16_t{0}));
    a.convertHUtoED();
    a.setCTVolume(makeCT({64, 32, 16}, 5.0, int16_t{0}));
    a.convertHUtoED();
    ASSERT_TRUE(a.getEDVolume() != nullptr);
    EXPECT_EQ(a.getEDVolume()->size(), a.getCTVolume()->size()) << "the probe must be the count-equal case";
    a.getEDVolume()->setGrid(makeCT({32, 32, 32}, 5.0, int16_t{0})->getGrid());   // stale layout
    std::fill(a.getEDVolume()->data(), a.getEDVolume()->data() + a.getEDVolume()->size(), -123.456);
    a.applyElectronDensityCurve(testCurve());
    EXPECT_DOUBLE_EQ(a.getEDVolume()->data()[0], -123.456)
        << "the refill wrote across grids that only share a voxel count";
    EXPECT_FALSE(a.electronDensityCurve() == testCurve())
        << "the bookkeeping claimed a refill that the grid guard refused";

    // Same dimensions, different spacing.
    PatientData b;
    b.setCTVolume(makeCT({32, 32, 32}, 5.0, int16_t{0}));
    b.convertHUtoED();
    b.setCTVolume(makeCT({32, 32, 32}, 3.0, int16_t{0}));
    b.convertHUtoED();
    b.getEDVolume()->setGrid(makeCT({32, 32, 32}, 5.0, int16_t{0})->getGrid());
    std::fill(b.getEDVolume()->data(), b.getEDVolume()->data() + b.getEDVolume()->size(), -123.456);
    b.applyElectronDensityCurve(testCurve());
    EXPECT_DOUBLE_EQ(b.getEDVolume()->data()[0], -123.456)
        << "the refill wrote across grids that only share a dimension";

    // The matching case must still refill, or the guard has become a refusal of everything.
    PatientData c;
    c.setCTVolume(makeCT({32, 32, 32}, 5.0, int16_t{0}));
    c.convertHUtoED();
    std::fill(c.getEDVolume()->data(), c.getEDVolume()->data() + c.getEDVolume()->size(), -123.456);
    c.applyElectronDensityCurve(testCurve());
    EXPECT_DOUBLE_EQ(c.getEDVolume()->data()[0], 1.0) << "a matching grid must still be refilled";
    EXPECT_TRUE(c.electronDensityCurve() == testCurve());
}

// The gate's rejections, at the type the machine file feeds. tests/io/test_machine_loader.cpp holds
// the file-level versions; these exist because the dose engine can be handed a programmatically
// built curve that never went near a file, and the same rules have to stop it.
TEST(HuToRedCurveTest, FromKnotsRejectsUnusableCurves) {
    EXPECT_THROW(HuToRedCurve::fromKnots({{0, 1.0}}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({{0, 1.0}, {0, 1.1}}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({{1000, 1.4}, {-1000, 0.001}}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({{-1000, 0.0}, {0, 1.0}}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({{-1000, -0.5}, {0, 1.0}}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({{0, 1.0}, {1000, 14.0}}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({{-40000, 0.001}, {0, 1.0}}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({{0, 1.0}, {40000, 1.4}}), std::invalid_argument);
    EXPECT_THROW(HuToRedCurve::fromKnots({{-1000, 0.001}, {0, std::nan("")}}), std::invalid_argument);

    // The bounds as stated: the ceiling is inclusive at 2.0, the floor is exclusive at 0.0, and the
    // HU bounds are the int16 endpoints themselves.
    EXPECT_NO_THROW(HuToRedCurve::fromKnots({{-1000, 0.001}, {0, 1.0}, {1000, 2.0}}));
    EXPECT_THROW(HuToRedCurve::fromKnots({{-1000, 0.001}, {0, 1.0}, {1000, 2.0000001}}),
                 std::invalid_argument);
    EXPECT_NO_THROW(HuToRedCurve::fromKnots({{-32768, 0.001}, {32767, 1.4}}));
}

// A curve may hold flat but never fall, and it must reach water. These are the shapes the two gates
// exist for; each was accepted before the gates existed, and each doses a patient whose densest
// tissue is less dense than something nearer the surface.
TEST(HuToRedCurveTest, FromKnotsRejectsNonMonotoneOrSubWaterCurves) {
    // Bone less dense than the soft tissue below it.
    EXPECT_THROW(HuToRedCurve::fromKnots({{0, 1.5}, {1000, 0.2}}), std::invalid_argument);
    // A descending ramp: density falls as HU rises at every step.
    EXPECT_THROW(HuToRedCurve::fromKnots({{-1000, 1.9}, {0, 1.0}, {1000, 0.1}}), std::invalid_argument);
    // The decimal-place slip the ceiling is documented against, in the downward direction: 1.4
    // written 0.14. Inside (0, 2.0] and ascending, so only the reach-water gate refuses it.
    EXPECT_THROW(HuToRedCurve::fromKnots({{-1000, 0.001}, {0, 0.1}, {1000, 0.14}}),
                 std::invalid_argument);
    // Monotone, inside the bounds, and still no patient surface anywhere.
    EXPECT_THROW(HuToRedCurve::fromKnots({{-1000, 0.001}, {1000, 0.02}}), std::invalid_argument);
    // Descending, and still reaching water: the case only the monotonicity gate can refuse, since
    // the reach-water gate is satisfied here. Without it the two gates would be interchangeable.
    EXPECT_THROW(HuToRedCurve::fromKnots({{-1000, 1.5}, {0, 1.2}, {1000, 1.4}}),
                 std::invalid_argument);

    // Plateaus are legal: a stiff bone end and a flat air floor are both real models, and the
    // existing test curves depend on them.
    EXPECT_NO_THROW(HuToRedCurve::fromKnots({{-1000, 0.001}, {0, 2.0}, {1000, 2.0}}));
    EXPECT_NO_THROW(HuToRedCurve::fromKnots({{-1000, 1.0}, {0, 1.0}, {1000, 1.0}}));
    EXPECT_NO_THROW(HuToRedCurve::fromKnots({{-1000, 0.001}, {0, 1.0}, {1000, 2.0}}));
}

// The equality the dose path reuses a cached volume on must read the knot VALUES. Two curves with
// the same knot count and one different value are the case a count-only comparison cannot separate,
// and the one where a reused volume silently doses on the previous machine's bone density.
TEST(HuToRedCurveTest, EqualityComparesKnotValuesNotKnotCounts) {
    const HuToRedCurve shipped = HuToRedCurve::defaultCurve();
    const HuToRedCurve boneDoubled = HuToRedCurve::fromKnots(
        {{-1000, 0.001}, {-700, 0.300}, {0, 1.000}, {100, 1.100}, {1000, 2.000}});
    ASSERT_EQ(boneDoubled.knots().size(), shipped.knots().size());
    EXPECT_FALSE(boneDoubled == shipped);
    EXPECT_FALSE(shipped == boneDoubled);

    // And the same curve rebuilt from the same knots must still compare equal, or the dose path
    // would re-convert on every machine that omits the key.
    EXPECT_TRUE(HuToRedCurve::fromKnots({{-1000, 0.001}, {-700, 0.300}, {0, 1.000},
                                        {100, 1.100}, {1000, 1.400}}) == shipped);

    // The consequence that matters: a differing-value/same-count machine curve must refill, not be
    // mistaken for the curve the volume already carries.
    Grid grid;
    grid.setDimensions(4, 1, 1);
    grid.setSpacing(1.0, 1.0, 1.0);
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    std::fill(ct->data(), ct->data() + ct->size(), int16_t{1000});

    PatientData patient;
    patient.setCTVolume(std::move(ct));
    patient.convertHUtoED();
    patient.applyElectronDensityCurve(boneDoubled);
    EXPECT_TRUE(patient.electronDensityCurve() == boneDoubled);
    EXPECT_DOUBLE_EQ(patient.getEDVolume()->data()[0], 2.0)
        << "a same-count curve with a different value was treated as the curve already in place";
}

// A default-constructed MachineData must carry the shipped curve, not an empty knot list: eval()
// reads its segment table unguarded, and every machine file that omits hu_to_red lands here.
TEST(HuToRedCurveTest, DefaultMachineDataCarriesTheShippedCurve) {
    const MachineData data;
    EXPECT_TRUE(data.huToRed == HuToRedCurve::defaultCurve());
    EXPECT_DOUBLE_EQ(data.huToRed.eval(0), 1.000);
    EXPECT_DOUBLE_EQ(data.huToRed.eval(-30000), 0.001);
    EXPECT_DOUBLE_EQ(data.huToRed.eval(30000), 1.400);
}

// A patient's electron-density volume starts on the shipped curve, so a machine that omits the key
// finds the volume it expects even if nothing ever converted it.
TEST(HuToRedCurveTest, FreshPatientReportsTheShippedCurve) {
    const PatientData patient;
    EXPECT_TRUE(patient.electronDensityCurve() == HuToRedCurve::defaultCurve());
}

} // namespace optirad::tests
