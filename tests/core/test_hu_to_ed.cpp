#include <gtest/gtest.h>

#include "core/PatientData.hpp"
#include "geometry/Grid.hpp"
#include "geometry/Volume.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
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

} // namespace optirad::tests
