// Analytic self-tests for the geometric plan-quality family added to PlanAnalysis.
//
// Every expectation below is derived by hand in the test comment, from a geometry small enough to
// count voxels on your fingers. None of them is produced by re-running the implementation: a test
// that compared paddickCI against (V_TV,RI)^2/(V_TV*V_RI) computed the same way the code does would
// survive any swap of two volumes, and every metric here is a ratio of three or nine such volumes,
// so the terms must be distinguishable to be caught. The fixtures are deliberately built so that
// V_TV,RI, V_TV and V_RI are three DIFFERENT numbers, and so that the nine gradient-index levels
// contribute nine different ratios.
//
// These are geometric descriptors computed on estimated, not commissioned, beam data. The tests
// certify the arithmetic, nothing about clinical validity.
#include "core/workflow/PlanAnalysis.hpp"
#include "geometry/Grid.hpp"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <sstream>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

using namespace optirad;

namespace {

/// Axis-aligned grid with its own spacing, so anisotropic voxels are exercised on purpose.
Grid makeBox(size_t nx, size_t ny, size_t nz, Vec3 spacing) {
    Grid g;
    g.setDimensions(nx, ny, nz);
    g.setSpacing(spacing[0], spacing[1], spacing[2]);
    g.setOrigin({0.0, 0.0, 0.0});
    return g;
}

PatientData makePatientWith(const Grid& grid,
                            const std::vector<std::tuple<std::string, std::string,
                                                         std::vector<size_t>, bool>>& structures) {
    PatientData patient;
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    patient.setCTVolume(std::move(ct));

    auto ss = std::make_unique<StructureSet>();
    for (const auto& [name, type, voxels, preRasterized] : structures) {
        auto s = std::make_unique<Structure>();
        s->setName(name);
        s->setType(type);
        s->setVoxelIndices(voxels);
        s->setPreRasterized(preRasterized);
        ss->addStructure(std::move(s));
    }
    patient.setStructureSet(std::move(ss));
    return patient;
}

std::vector<size_t> allVoxels(size_t n) {
    std::vector<size_t> v(n);
    std::iota(v.begin(), v.end(), 0);
    return v;
}

/// Every `step`-th index below `n`, used to give the fixture's two structures different masks.
std::vector<size_t> strided(size_t n, size_t step) {
    std::vector<size_t> v;
    for (size_t i = 0; i < n; i += step) v.push_back(i);
    return v;
}

DoseMatrix makeDose(const Grid& grid, const std::vector<double>& values) {
    DoseMatrix dose;
    dose.setGrid(grid);
    dose.allocate();
    std::copy(values.begin(), values.end(), dose.data());
    return dose;
}

const StructureDoseStats* find(const std::vector<StructureDoseStats>& stats,
                               const std::string& name) {
    for (const auto& s : stats)
        if (s.name == name) return &s;
    return nullptr;
}

} // namespace

// ── Fixture A: a uniform cube entirely inside the reference isodose ──────────────────────────
//
// 3x3x3 dose grid, every voxel exactly 60 Gy, prescription 60 Gy, target = all 27 voxels.
// Voxel volume = 1 mm³ = 0.001 cm³.
//
//   V_TV      = 27 voxels  = 0.027 cm³
//   V_RI      = 27 voxels  = 0.027 cm³   (all voxels are >= 60)
//   V_TV,RI   = 27 voxels  = 0.027 cm³
//   V_50%     = 27 voxels  = 0.027 cm³   (all voxels are >= 30)
//
//   paddickCI = V_TV,RI² / (V_TV · V_RI) = 27² / (27·27) = 1 exactly
//   R50       = V_50% / V_TV = 27/27 = 1
//   GI        = Σ_{i=1..9} V_RI,i / V_PI,i = 9 × (27/27) = 9 exactly
//               (levels 1.0, 0.9 … 0.2 × 60 Gy; every voxel clears every threshold)
//   DSC       = (V_100% / V_50%)^(1/3) = (27/27)^(1/3) = 1
//   volumeCm3 = 27 × 0.001 = 0.027
//   integralDose = Σ dose · voxvol = 27 × 60 × 0.001 = 1.62 Gy·cm³
//
// A perfectly conformal, perfectly steep plan is the one case where all four indices are pinned to
// exact integers, so any dropped level, swapped term or wrong volume moves at least one of them.
TEST(PlanQualityIndices, UniformCubeInsideReferenceIsodoseIsExactlyIdeal) {
    const Grid grid = makeBox(3, 3, 3, {1.0, 1.0, 1.0});
    auto patient = makePatientWith(grid, {{"PTV", "TARGET", allVoxels(27), false}});
    auto dose = makeDose(grid, std::vector<double>(27, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    EXPECT_DOUBLE_EQ(s.paddickCI, 1.0);
    EXPECT_DOUBLE_EQ(s.r50, 1.0);
    EXPECT_DOUBLE_EQ(s.gradientIndex, 9.0);
    EXPECT_DOUBLE_EQ(s.doseGradientScore, 1.0);
    EXPECT_DOUBLE_EQ(s.volumeCm3, 0.027);
    EXPECT_DOUBLE_EQ(s.refIsoDoseVolumeCm3, 0.027);
    EXPECT_DOUBLE_EQ(s.halfRefIsoDoseVolumeCm3, 0.027);
    EXPECT_NEAR(s.integralDoseGyCm3, 1.62, 1e-12);

    // The legacy coverage ratio is a DIFFERENT quantity and must stay 1 here too — but it is 1 for
    // a different reason (full coverage), and fixture B separates the two.
    EXPECT_DOUBLE_EQ(s.conformityIndex, 1.0);
}

// ── Fixture B: a linear dose ramp along one axis ─────────────────────────────────────────────
//
// 1x1x11 grid, dose[k] = 60 − 5k for k = 0…10, i.e. 60, 55, 50, 45, 40, 35, 30, 25, 20, 15, 10.
// Prescription 60 Gy. Target = voxels k = 0…3 (doses 60, 55, 50, 45), so V_TV = 4 voxels.
// Voxel volume = 1 mm³ = 0.001 cm³.
//
// Dose-grid voxel counts at each gradient-index level (dose >= threshold):
//   level  frac  threshold  count   (which values clear it)
//    1     1.0     60         1     60
//    2     0.9     54         2     60,55
//    3     0.8     48         3     +50
//    4     0.7     42         4     +45
//    5     0.6     36         5     +40
//    6     0.5     30         7     +35,30          ← the ramp steps by 5, so 30 is reached at k=6
//    7     0.4     24         8     +25
//    8     0.3     18         9     +20
//    9     0.2     12        10     +15
//
// Target voxels at or above each threshold (V_PI,i): 1, 2, 3, 4, 4, 4, 4, 4, 4.
//
//   paddickCI = V_TV,RI² / (V_TV · V_RI) = 1² / (4 · 1) = 0.25
//   R50        = V_50% / V_TV = 7 / 4 = 1.75
//   GI         = 1/1 + 2/2 + 3/3 + 4/4 + 5/4 + 7/4 + 8/4 + 9/4 + 10/4
//              = 4 + (5+7+8+9+10)/4 = 4 + 39/4 = 13.75
//   DSC        = (V_100% / V_50%)^(1/3) = (1/7)^(1/3) = 0.5227579585747008…
//   volumeCm3  = 4 × 0.001 = 0.004
//   integralDose = (60+55+50+45) × 0.001 = 0.21 Gy·cm³
//
// The nine levels contribute five DIFFERENT ratios (1, 5/4, 7/4, 2, 5/2), so dropping a level,
// starting the sum at the wrong one, or using the wrong count in numerator or denominator moves GI.
TEST(PlanQualityIndices, LinearRampGivesHandCountedR50GiDscAndPaddick) {
    const Grid grid = makeBox(1, 1, 11, {1.0, 1.0, 1.0});
    std::vector<double> values(11);
    for (size_t k = 0; k < 11; ++k) values[k] = 60.0 - 5.0 * static_cast<double>(k);
    auto patient = makePatientWith(grid, {{"PTV", "TARGET", {0, 1, 2, 3}, false}});
    auto dose = makeDose(grid, values);

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    EXPECT_DOUBLE_EQ(s.paddickCI, 0.25);
    EXPECT_DOUBLE_EQ(s.r50, 1.75);
    EXPECT_DOUBLE_EQ(s.gradientIndex, 13.75);
    EXPECT_NEAR(s.doseGradientScore, std::pow(1.0 / 7.0, 1.0 / 3.0), 1e-12);
    EXPECT_DOUBLE_EQ(s.refIsoDoseVolumeCm3, 0.001);
    EXPECT_DOUBLE_EQ(s.halfRefIsoDoseVolumeCm3, 0.007);
    EXPECT_DOUBLE_EQ(s.volumeCm3, 0.004);
    EXPECT_NEAR(s.integralDoseGyCm3, 0.21, 1e-12);

    // The legacy coverage ratio on this fixture is V_RI∩TV / V_TV = 1/4 — numerically equal to
    // paddickCI here by coincidence of this geometry, which is why fixture C (where the two
    // differ, 1 vs 1/3) also exists.
    EXPECT_NEAR(s.conformityIndex, 0.25, 1e-12);
}

// ── Fixture C: spill outside the target separates Paddick CI from the coverage ratio ─────────
//
// 1x1x8 grid, dose[k] = 60 for k = 0…5 and 0 for k = 6…7. Prescription 60 Gy.
// Target = voxels k = 0…1, so V_TV = 2 voxels.
//
//   V_RI    = 6 voxels (k=0…5)   V_TV,RI = 2   V_TV = 2
//   paddickCI = 2² / (2 · 6) = 4/12 = 1/3
//   conformityIndex (coverage) = 2/2 = 1        ← the two MUST differ: a coverage ratio of 1 with
//                                                  a conformity index of 1/3 is the whole point of
//                                                  adding Paddick's CI alongside the old field.
//   V_50%   = 6 (all six are >= 30) → R50 = 6/2 = 3
//   V_PI,i  = 2 for every level (both target voxels are at 60 Gy)
//   GI = 6/2 × 9 levels = 27
//   DSC = (6/6)^(1/3) = 1
TEST(PlanQualityIndices, IsodoseSpillOutsideTargetLowersPaddickButNotCoverage) {
    const Grid grid = makeBox(1, 1, 8, {1.0, 1.0, 1.0});
    std::vector<double> values(8, 0.0);
    for (size_t k = 0; k < 6; ++k) values[k] = 60.0;
    auto patient = makePatientWith(grid, {{"PTV", "TARGET", {0, 1}, false}});
    auto dose = makeDose(grid, values);

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    EXPECT_NEAR(s.paddickCI, 1.0 / 3.0, 1e-12);
    EXPECT_DOUBLE_EQ(s.conformityIndex, 1.0);
    EXPECT_DOUBLE_EQ(s.r50, 3.0);
    EXPECT_DOUBLE_EQ(s.gradientIndex, 27.0);
    EXPECT_DOUBLE_EQ(s.doseGradientScore, 1.0);
}

// ── Fixture D: anisotropic voxels ────────────────────────────────────────────────────────────
//
// Spacing (1.5, 2.0, 3.0) mm ⇒ voxel volume = 9 mm³ = 0.009 cm³. 2x2x2 = 8 voxels at 50 Gy,
// prescription 60 Gy so the reference isodose is EMPTY.
//
//   volumeCm3    = 8 × 0.009 = 0.072
//   integralDose = 8 × 50 × 0.009 = 3.6 Gy·cm³
//   V_RI = 0 (nothing reaches 60 Gy) ⇒ paddickCI = 0 and refIsoDoseVolume = 0
//   V_50% = V(>= 30 Gy) = all 8 voxels = 0.072 ⇒ R50 = 0.072 / 0.072 = 1
// ── Fixture C2: a shell sitting EXACTLY on an isodose level at rx = 63 Gy ─────────────────────
//
// 63 Gy is the Burdenko cohort's own prescription, and it is the case that exposes how the level
// thresholds are formed. A vendor RTDOSE voxel is `stored * DoseGridScaling`; with a scaling of
// 0.01 the value 5040 decodes to 50.4 as a double, i.e. 0x4049333333333333. The threshold written
// as the fraction product `0.8 * 63.0` is 0x4049333333333334 — one ulp HIGHER — so a voxel that is
// exactly on the 80% level fails `>=` and is dropped from that shell. Levels 40% and 20% are off the
// same way at rx = 63, and level 70% is off the OTHER way: `(7/10)*63.0` = 44.099999999999994, one
// ulp BELOW the level, which admits voxels strictly under 44.1 rather than dropping them. The old
// bug was not one-directional.
//
// This fixture is a SIMULATION of on-level voxels, and that distinction matters. Measured over all
// 37 patients on disk with an RTDOSE, the number of voxels sitting exactly on a moved level is ZERO
// and V_RI is identical at all nine levels for all 37 — the fix changes no reported index on any
// plan on disk. What it removes is the misclassification that fires WHEN a shell lands exactly on a
// level, which 0.01 Gy-quantised vendor dose can produce. This fixture is how that case is pinned
// without waiting for a patient to exhibit it; it is not evidence that any patient does.
//
// The fix forms the threshold as `prescribedDose * k / 10.0` with integer k, which is the correctly
// rounded double of the decimal level for every whole-Gy prescription (verified exhaustively over
// rx = 1…1000 Gy × the nine levels: 0 of 9000 pairs mismatch, where `(k/10.0)·rx` mismatches 2149
// and `(rx/10.0)·k` mismatches 2020 — regenerate with the command recorded in docs/core.md), and
// returns `prescribedDose` unchanged for k = 10 rather than `rx * 10 / 10.0`, which is NOT the
// identity for arbitrary doubles (defensive only: it is the identity for every prescription on a
// 0.1 Gy grid, and for all 37 prescriptions on disk).
//
// A tolerance band was the other candidate and was rejected: it admits every voxel within the band,
// not just the one on the level, so it would change which voxels count at NEIGHBOURING levels too
// and make the answer depend on the size of the tolerance. The exact form changes nothing except
// the voxels that are genuinely on the level, which is the whole point of a `>=` level set.
//
// Grid 1x1x12 @ 1 mm (voxel volume 0.001 cm³), rx = 63 Gy. Doses are the DICOM-decoded values
// (verified bit-identical to the literals below), laid out so each level is hit exactly once:
//
//   k :  0    1    2     3   4     5   6     7   8     9   10    11
//   d : 63.0 55.0 50.4  48.0 44.1  35.0 31.5  28.0 25.2  20.0 12.6  8.0
//   T :  ✓         ✓         ✓         ✓         ✓         ✓
//
// Thresholds (new): 63.0, 56.7, 50.4, 44.1, 37.8, 31.5, 25.2, 18.9, 12.6
//   V_RI,i  (whole grid, >= level) : 1, 1, 3, 5, 5, 7, 9, 10, 11   voxels
//   V_PI,i  (target only)          : 1, 1, 2, 3, 3, 4, 5,  5,  6   voxels
//   GI = 1/1 + 1/1 + 3/2 + 5/3 + 5/3 + 7/4 + 9/5 + 10/5 + 11/6 = 14.216666666666667
//
// With the old fraction form the thresholds at levels 8, 7, 4 and 2 are one ulp too high, so the
// on-level voxels drop out: V_RI = 1,1,2,5,5,7,8,10,10 and V_PI = 1,1,1,3,3,4,4,5,5, giving
// GI = 15.083333333333334. That is the number this test must NOT report.
//
// CI, R50 and DSC are deliberately insensitive to this bug on this fixture (the 100% and 50% levels
// are exact in both formulations), so they are asserted equal to pin down that only the eight
// off-by-one-ulp levels moved — the fixture would be too weak if everything changed.
TEST(PlanQualityIndices, ShellExactlyOnAnIsodoseLevelAt63GyIsCounted) {
    const Grid grid = makeBox(1, 1, 12, {1.0, 1.0, 1.0});
    // Written as the DICOM decode would produce them, to make the provenance unmistakable.
    std::vector<double> values;
    for (const int stored : {6300, 5500, 5040, 4800, 4410, 3500, 3150, 2800, 2520, 2000, 1260, 800})
        values.push_back(static_cast<double>(stored) * 0.01);
    // Target = the six voxels sitting exactly on a level (63.0, 50.4, 44.1, 31.5, 25.2, 12.6).
    auto patient = makePatientWith(grid, {{"PTV", "TARGET", {0, 2, 4, 6, 8, 10}, false}});
    auto dose = makeDose(grid, values);

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 63.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    EXPECT_DOUBLE_EQ(s.gradientIndex, 14.216666666666667);

    // Unchanged by the threshold fix — asserted so the test cannot pass by moving everything.
    EXPECT_NEAR(s.paddickCI, 1.0 / 6.0, 1e-12);          // V_TV,RI=1, V_TV=6, V_RI=1 → 1/(6·1)·1
    EXPECT_DOUBLE_EQ(s.r50, 7.0 / 6.0);                  // V_50% = 7 voxels, V_TV = 6
    EXPECT_NEAR(s.doseGradientScore, std::cbrt(1.0 / 7.0), 1e-12);
    EXPECT_DOUBLE_EQ(s.refIsoDoseVolumeCm3, 0.001);
    EXPECT_DOUBLE_EQ(s.halfRefIsoDoseVolumeCm3, 0.007);
    EXPECT_NEAR(s.conformityIndex, 1.0 / 6.0, 1e-12);
}

// ── The k == 10 branch: the reference isodose IS the prescription, not an approximation of it ───
//
// `isoThreshold` special-cases k = 10 and returns `prescribedDose` unchanged instead of computing
// `rx * 10 / 10.0`. That branch is DEFENSIVE rather than load-bearing for this cohort — it is the
// identity for every prescription on a 0.1 Gy grid and for all 37 prescriptions in data/dicom/ — but
// it is not the identity for an arbitrary double, and until now nothing in the suite reached it:
// deleting the branch left every test green, because every fixture prescription is one where
// `rx * 10 / 10.0 == rx`.
//
// The fixture uses a prescription for which the identity DOES fail. rx = 0x1.d3c26833bfcc1p+5
// (58.469925312319454) is a double where `rx * 10.0 / 10.0` rounds to the NEXT double up,
// 0x1.d3c26833bfcc2p+5. So the computed threshold is one ulp ABOVE the prescription, exactly the
// failure mode the fraction form produces at rx = 63 — and a voxel sitting exactly on the reference
// isodose would be dropped from V_RI.
//
// Grid 1x1x2 @ 1 mm, dose = {rx, nextafter(rx, 0)}: exactly ONE voxel is at or above the reference
// isodose, so V_RI = 0.001 cm3. Deleting the branch moves the threshold above BOTH voxels and V_RI
// comes out 0 — which also zeroes paddickCI and DSC, so the three are asserted together rather than
// trusting one of them.
TEST(PlanQualityIndices, ReferenceIsodoseIsThePrescriptionItself) {
    const double rx = 58.469925312319454;
    ASSERT_NE(rx * 10.0 / 10.0, rx)
        << "fixture is stale: rx * 10 / 10 is the identity for this value, so the branch is not "
           "being exercised";
    ASSERT_GT(rx * 10.0 / 10.0, rx) << "fixture expects the computed threshold to round UP";

    const Grid grid = makeBox(1, 1, 2, {1.0, 1.0, 1.0});
    const double justBelow = std::nextafter(rx, 0.0);
    auto patient = makePatientWith(grid, {{"PTV", "TARGET", allVoxels(2), false}});
    auto dose = makeDose(grid, {rx, justBelow});

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, rx);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    // One voxel exactly on the prescription clears the reference isodose.
    EXPECT_DOUBLE_EQ(s.refIsoDoseVolumeCm3, 0.001);
    EXPECT_GT(s.paddickCI, 0.0) << "V_RI collapsed to 0: the k == 10 branch was dropped";
    EXPECT_GT(s.doseGradientScore, 0.0);
    // The 50 % level is unaffected by the branch (5/10 is not special-cased), so it stays 2 voxels.
    EXPECT_DOUBLE_EQ(s.halfRefIsoDoseVolumeCm3, 0.002);
}

//   Thresholds are 60, 54, 48, 42, 36, 30, 24, 18, 12. Against a flat 50 Gy the first two are
//   empty and the remaining seven are full, in both the target and the dose grid
//   ⇒ GI = 7 × (0.072/0.072) = 7
//   DSC = (V_100% / V_50%)^(1/3) = (0/8)^(1/3) = 0
//
// An implementation that assumed isotropic 1 mm voxels would report 0.008 and 0.4; one that used
// only the in-plane spacing would report 0.0045 and 0.225. Both are caught.
TEST(PlanQualityIndices, VolumeAndIntegralDoseUsePerAxisCtSpacing) {
    const Grid grid = makeBox(2, 2, 2, {1.5, 2.0, 3.0});
    auto patient = makePatientWith(grid, {{"PTV", "TARGET", allVoxels(8), false}});
    auto dose = makeDose(grid, std::vector<double>(8, 50.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    EXPECT_NEAR(s.volumeCm3, 0.072, 1e-12);
    EXPECT_NEAR(s.integralDoseGyCm3, 3.6, 1e-12);
    // No voxel reaches 60 Gy: the reference isodose volume is empty, so the indices that need it
    // stay 0 rather than dividing by zero.
    EXPECT_DOUBLE_EQ(s.paddickCI, 0.0);
    EXPECT_DOUBLE_EQ(s.doseGradientScore, 0.0);
    EXPECT_DOUBLE_EQ(s.refIsoDoseVolumeCm3, 0.0);
    // The 50 % isodose IS non-empty, and R50/GI count only the levels that exist.
    EXPECT_NEAR(s.halfRefIsoDoseVolumeCm3, 0.072, 1e-12);
    EXPECT_NEAR(s.r50, 1.0, 1e-12);
    EXPECT_NEAR(s.gradientIndex, 7.0, 1e-12);
}

// ── Fixture E: body provenance ───────────────────────────────────────────────────────────────
//
// BodyContourGenerator is the only production code that marks a structure pre-rasterised, so the
// flag distinguishes the auto-generated BODY (which flood-fills lung air and other internal
// cavities into the envelope) from an EXTERNAL contour that came from the patient's RTSTRUCT.
// The two must be distinguishable in the output because integral dose is NOT comparable across the
// two conventions. It is not merely larger or smaller on a cavity-filling envelope: a controlled
// A/B on real patients (same patient, same dose, imported EXTERNAL vs generated BODY) gave
// −0.06 %, −0.34 % and +0.04 % — no consistent sign, because the envelope adds low-dose extruded
// tissue while the cavities it fills remove high-dose ones. Mixing them silently would poison the
// vendor RTDOSE comparison, so the provenance is tagged rather than the numbers being compared.
TEST(PlanQualityIndices, BodySourceDistinguishesGeneratedFromImportedExternal) {
    const Grid grid = makeBox(1, 1, 4, {1.0, 1.0, 1.0});
    auto patient = makePatientWith(grid, {
        {"BODY", "EXTERNAL", allVoxels(4), true},          // generated
        {"EXTERNAL", "EXTERNAL", allVoxels(4), false},     // imported
    });
    auto dose = makeDose(grid, {60.0, 60.0, 60.0, 60.0});

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    ASSERT_EQ(stats.size(), 2u);
    const auto* gen = find(stats, "BODY");
    const auto* imp = find(stats, "EXTERNAL");
    ASSERT_NE(gen, nullptr);
    ASSERT_NE(imp, nullptr);

    EXPECT_EQ(gen->bodySource, "generated-body");
    EXPECT_EQ(imp->bodySource, "imported-external");
    // Same geometry and dose ⇒ identical integral dose, which is precisely why the tag is needed.
    EXPECT_NEAR(gen->integralDoseGyCm3, 0.24, 1e-12);
    EXPECT_NEAR(imp->integralDoseGyCm3, 0.24, 1e-12);
    // A non-external structure carries no tag at all.
    auto targetOnly = makePatientWith(grid, {{"PTV", "TARGET", allVoxels(4), false}});
    const auto tstats = PlanAnalysis::computeStats(dose, targetOnly, grid, 60.0);
    ASSERT_EQ(tstats.size(), 1u);
    EXPECT_TRUE(tstats.front().bodySource.empty());
}

// ── Fixture F: course-level aggregate ────────────────────────────────────────────────────────
//
// Two targets and one body on a 1x1x8 grid, every dose voxel at 60 Gy, prescription 60 Gy.
// Voxel volume 0.001 cm³, so V_RI = V_50% = 8 × 0.001 = 0.008 cm³.
//
//   PTV_big   (4 voxels): V_TV = 0.004, V_TV,RI = 0.004
//     paddickCI = 0.004² / (0.004 · 0.008) = 0.5
//     R50       = 0.008 / 0.004 = 2
//     V_PI,i    = 0.004 at every level ⇒ GI = 9 × (0.008/0.004) = 18
//     DSC       = (0.008/0.008)^(1/3) = 1
//   PTV_small (2 voxels): paddickCI = 0.002²/(0.002·0.008) = 0.25 — also has indices, so the
//     aggregate must pick the LARGER volume, not the first or the better-conforming one.
//   BODY (8 voxels at 60 Gy): integral dose = 8 × 60 × 0.001 = 0.48 Gy·cm³,
//     mean body dose = 0.48 / 0.008 = 60 Gy.
TEST(PlanQualityIndices, AggregateTakesLargestTargetAndBody) {
    const Grid grid = makeBox(1, 1, 8, {1.0, 1.0, 1.0});
    auto patient = makePatientWith(grid, {
        {"PTV_small", "TARGET", {0, 1}, false},
        {"PTV_big", "TARGET", {0, 1, 2, 3}, false},
        {"BODY", "EXTERNAL", allVoxels(8), true},
    });
    auto dose = makeDose(grid, std::vector<double>(8, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);

    ASSERT_TRUE(q.valid);
    EXPECT_EQ(q.targetName, "PTV_big");
    EXPECT_EQ(q.bodyName, "BODY");
    EXPECT_EQ(q.bodySource, "generated-body");
    EXPECT_NEAR(q.paddickCI, 0.5, 1e-12);
    EXPECT_NEAR(q.r50, 2.0, 1e-12);
    EXPECT_NEAR(q.gradientIndex, 18.0, 1e-12);
    EXPECT_NEAR(q.doseGradientScore, 1.0, 1e-12);
    EXPECT_NEAR(q.targetVolumeCm3, 0.004, 1e-12);
    EXPECT_NEAR(q.referenceIsoDoseVolumeCm3, 0.008, 1e-12);
    EXPECT_NEAR(q.halfRefIsoDoseVolumeCm3, 0.008, 1e-12);
    EXPECT_NEAR(q.integralDoseGyCm3, 0.48, 1e-12);
    EXPECT_NEAR(q.meanBodyDoseGy, 60.0, 1e-12);
    EXPECT_DOUBLE_EQ(q.prescribedDoseGy, 60.0);
}

// ── Fixture G2: the coverage gate on target selection ────────────────────────────────────────
//
// 1x1x10 grid, dose 60 Gy in voxels 0…2 and 10 Gy in voxels 3…9. Prescription 60 Gy.
//   PTV        = voxels 0…2   (3 voxels, 0.003 cm³): every voxel at 60 ⇒ conformityIndex = 1
//   Brain-PTV  = all 10 voxels (0.010 cm³):          3 of 10 at 60   ⇒ conformityIndex = 0.3
//
// V_RI = V_50% = 3 voxels = 0.003 cm³ (only the three 60 Gy voxels clear the lowest threshold,
// 12 Gy, so V_RI,i = 0.003 at all nine levels).
//   PTV       (samples 60,60,60): V_TV = 0.003, V_TV,RI = 0.003, V_PI,i = 0.003 at all nine
//     paddickCI = 0.003²/(0.003·0.003) = 1;  R50 = 0.003/0.003 = 1;  GI = 9;  DSC = 1
//   Brain-PTV (samples 60,60,60,10×7): V_TV = 0.010, V_TV,RI = 0.003, V_PI,i = 0.003 at all nine
//     paddickCI = 0.003²/(0.010·0.003) = 0.3;  R50 = 0.003/0.010 = 0.3;  GI = 9;  DSC = 1
//
// GI and DSC coincide here (both structures see the same V_PI,i), so the discriminating pair is
// paddickCI and R50: 1 vs 0.3. Brain-PTV is the LARGER structure, so a pure largest-volume rule
// would report the whole-brain ROI's indices for a focal plan; the gate must pick PTV.
TEST(PlanQualityIndices, AggregatePrefersCoveredTargetOverLargerUncoveredOne) {
    const Grid grid = makeBox(1, 1, 10, {1.0, 1.0, 1.0});
    std::vector<double> values(10, 10.0);
    for (size_t k = 0; k < 3; ++k) values[k] = 60.0;
    auto patient = makePatientWith(grid, {
        {"Brain-PTV", "PTV", allVoxels(10), false},
        {"PTV", "PTV", {0, 1, 2}, false},
        {"BODY", "EXTERNAL", allVoxels(10), true},
    });
    auto dose = makeDose(grid, values);

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);

    ASSERT_TRUE(q.valid);
    EXPECT_EQ(q.targetName, "PTV");
    EXPECT_TRUE(q.targetWellCovered);
    EXPECT_NEAR(q.paddickCI, 1.0, 1e-12);
    EXPECT_NEAR(q.r50, 1.0, 1e-12);
    EXPECT_NEAR(q.gradientIndex, 9.0, 1e-12);
}

// When NO target reaches the prescription, the aggregate still reports the largest one and flags
// it, rather than silently returning nothing.
TEST(PlanQualityIndices, AggregateFallsBackToLargestTargetAndFlagsPoorCoverage) {
    const Grid grid = makeBox(1, 1, 10, {1.0, 1.0, 1.0});
    std::vector<double> values(10, 10.0);
    for (size_t k = 0; k < 3; ++k) values[k] = 60.0;
    auto patient = makePatientWith(grid, {
        {"Brain-PTV", "PTV", allVoxels(10), false},
        {"BODY", "EXTERNAL", allVoxels(10), true},
    });
    auto dose = makeDose(grid, values);

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);

    ASSERT_TRUE(q.valid);
    EXPECT_EQ(q.targetName, "Brain-PTV");
    EXPECT_FALSE(q.targetWellCovered) << "0.3 coverage must be flagged, not hidden";
    EXPECT_NEAR(q.paddickCI, 0.3, 1e-12);
    EXPECT_NEAR(q.r50, 0.3, 1e-12);
}

// When the gate rejects EVERY target, the fallback must still be the LARGEST one, not merely the
// first or the smallest. Two uncovered targets of different size are needed to exercise that: with
// one target the fallback has no choice to make, and the selection comparison is untested.
//
// 1x1x10 dose grid, 1 mm³ voxels. Voxels 0..2 = 60 Gy, voxels 3..9 = 10 Gy. Prescription 60 Gy.
//   BigPTV   = all 10 voxels   -> coverage 3/10  = 0.3,  volume 10 mm³
//   SmallPTV = voxels {0,1,2,3} -> coverage 3/4  = 0.75, volume 4 mm³   (both below the 0.9 gate)
//   BODY     = all 10 voxels (imported)
// Grid-wide isodose counts: thresholds are 60,54,…,12 Gy and every non-target voxel is 10 Gy, below
// all of them, so isoCounts[k] = 3 for every level k. Both targets contain exactly the three 60 Gy
// voxels, so targetAbove[k] = 3 for every level too.
//   BigPTV:   paddickCI = V_TV,RI²/(V_TV·V_RI) = 3²/(10·3) = 0.3;  r50 = 3/10 = 0.3
//             GI = Σ_i 3/3 over 9 levels = 9;  DSC = (3/3)^(1/3) = 1
//   SmallPTV: paddickCI = 3²/(4·3) = 0.75;    r50 = 3/4  = 0.75   (what a smallest-wins bug gives)
//   BODY integral dose = (3·60 + 7·10) Gy · 1 mm³ = 250 Gy·mm³ = 0.250 Gy·cm³
TEST(PlanQualityIndices, FallbackWhenNoTargetPassesTheGateStillPicksTheLargest) {
    const Grid grid = makeBox(1, 1, 10, {1.0, 1.0, 1.0});
    std::vector<double> values(10, 10.0);
    for (size_t k = 0; k < 3; ++k) values[k] = 60.0;
    auto patient = makePatientWith(grid, {
        {"BigPTV", "PTV", allVoxels(10), false},
        {"SmallPTV", "PTV", {0, 1, 2, 3}, false},
        {"BODY", "EXTERNAL", allVoxels(10), true},
    });
    auto dose = makeDose(grid, values);

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const StructureDoseStats* big = find(stats, "BigPTV");
    const StructureDoseStats* small = find(stats, "SmallPTV");
    ASSERT_NE(big, nullptr);
    ASSERT_NE(small, nullptr);
    ASSERT_LT(big->conformityIndex, PlanQualityIndices::kMinTargetCoverage);
    ASSERT_LT(small->conformityIndex, PlanQualityIndices::kMinTargetCoverage);
    ASSERT_GT(big->volumeCm3, small->volumeCm3);

    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    ASSERT_TRUE(q.valid);
    EXPECT_EQ(q.targetName, "BigPTV") << "fallback must be the LARGEST target, not the smallest";
    EXPECT_FALSE(q.targetWellCovered);
    EXPECT_NEAR(q.paddickCI, 0.3, 1e-12);
    EXPECT_NEAR(q.r50, 0.3, 1e-12);
    EXPECT_NEAR(q.gradientIndex, 9.0, 1e-12);
    EXPECT_NEAR(q.doseGradientScore, 1.0, 1e-12);
    EXPECT_NEAR(q.targetVolumeCm3, 0.010, 1e-12);
    EXPECT_NEAR(q.integralDoseGyCm3, 0.250, 1e-12);
}

// Boundary of the coverage gate: a target whose coverage is EXACTLY kMinTargetCoverage must pass
// it, and must still beat a smaller fully-covered target on volume.
//
// 1x1x10 dose grid, 1 mm³ voxels. Voxels 0..8 = 60 Gy, voxel 9 = 10 Gy. Prescription 60 Gy.
//   PTV = all 10 voxels  -> coverage = 9/10 = 0.9 exactly (9.0/10.0 is bit-identical to the
//                            literal 0.9, so this is an exact boundary test, not a near-miss)
//   GTV = voxels {0,1,2} -> coverage = 3/3 = 1.0, volume 3 (smaller, so it must LOSE to PTV)
//   BODY = all 10 voxels (imported)
// Dose-grid isodose counts: every level 60,54,48,42,36,30,24,18,12 Gy is exceeded by exactly the
// nine 60 Gy voxels (10 Gy is below all of them), so isoCounts[k] = 9 for all nine levels, and
// targetAbove[k] = 9 for PTV.
//   paddickCI = V_TV,RI²/(V_TV·V_RI) = 9²/(10·9) = 0.9
//   r50       = V_50%/V_TV = 9/10 = 0.9
//   GI        = Σ_i V_RI,i/V_PI,i = 9 × (9/9) = 9 exactly
//   DSC       = (V_100%/V_50%)^(1/3) = (9/9)^(1/3) = 1
// If the gate were `>` instead of `>=`, or its threshold raised above 0.9, PTV would fail it and
// the aggregate would fall through to GTV — caught by the targetName assertion.
TEST(PlanQualityIndices, CoverageExactlyAtTheGateThresholdIsAccepted) {
    const Grid grid = makeBox(1, 1, 10, {1.0, 1.0, 1.0});
    std::vector<double> values(10, 60.0);
    values[9] = 10.0;
    auto patient = makePatientWith(grid, {
        {"PTV", "PTV", allVoxels(10), false},
        {"GTV", "GTV", {0, 1, 2}, false},
        {"BODY", "EXTERNAL", allVoxels(10), true},
    });
    auto dose = makeDose(grid, values);

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const StructureDoseStats* ptv = find(stats, "PTV");
    ASSERT_NE(ptv, nullptr);
    ASSERT_DOUBLE_EQ(ptv->conformityIndex, PlanQualityIndices::kMinTargetCoverage)
        << "fixture must sit exactly on the gate, not near it";

    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    ASSERT_TRUE(q.valid);
    EXPECT_EQ(q.targetName, "PTV") << "exactly-at-threshold coverage must pass the gate";
    EXPECT_TRUE(q.targetWellCovered);
    EXPECT_NEAR(q.paddickCI, 0.9, 1e-12);
    EXPECT_NEAR(q.r50, 0.9, 1e-12);
    EXPECT_NEAR(q.gradientIndex, 9.0, 1e-12);
    EXPECT_NEAR(q.doseGradientScore, 1.0, 1e-12);
    EXPECT_NEAR(q.targetVolumeCm3, 0.010, 1e-12);
    EXPECT_NEAR(q.referenceIsoDoseVolumeCm3, 0.009, 1e-12);
    EXPECT_NEAR(q.halfRefIsoDoseVolumeCm3, 0.009, 1e-12);
    // BODY integral dose: 9*60 + 10 = 550 Gy over 10 mm³ = 0.550 Gy·cm³.
    EXPECT_NEAR(q.integralDoseGyCm3, 0.550, 1e-12);
    EXPECT_EQ(q.bodySource, "generated-body");
}

// An aggregate must not pick a body whose provenance is ambiguous. With one imported EXTERNAL and
// one generated BODY present, "the" integral dose is undefined, so the aggregate refuses.
TEST(PlanQualityIndices, AggregateRefusesWhenBodyConventionsConflict) {
    const Grid grid = makeBox(1, 1, 4, {1.0, 1.0, 1.0});
    auto patient = makePatientWith(grid, {
        {"PTV", "TARGET", allVoxels(4), false},
        {"BODY", "EXTERNAL", allVoxels(4), true},
        {"EXTERNAL", "EXTERNAL", allVoxels(4), false},
    });
    auto dose = makeDose(grid, std::vector<double>(4, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    EXPECT_FALSE(q.valid);
    EXPECT_DOUBLE_EQ(q.integralDoseGyCm3, 0.0);
}

// No body at all ⇒ no integral dose is reported, even though the target indices are fine.
TEST(PlanQualityIndices, AggregateWithoutBodyHasNoIntegralDose) {
    const Grid grid = makeBox(1, 1, 4, {1.0, 1.0, 1.0});
    auto patient = makePatientWith(grid, {{"PTV", "TARGET", allVoxels(4), false}});
    auto dose = makeDose(grid, std::vector<double>(4, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    EXPECT_FALSE(q.valid);
    EXPECT_FALSE(q.hasBody);
}

// ── Determinism ──────────────────────────────────────────────────────────────────────────────
//
// The isodose counting pass is parallel over the dose grid. Its accumulators are integers combined
// after the parallel region, so the result must be bit-identical for any thread schedule. Running
// the whole computation at 1 thread and at the maximum available and comparing the NEW fields with
// == (not EXPECT_NEAR) is the order-independence proof; the pre-existing fields are covered by the
// regression test below.
TEST(PlanQualityIndices, IsodoseCountsAreThreadScheduleIndependent) {
    const Grid grid = makeBox(4, 4, 6, {1.0, 1.0, 1.0});
    const size_t n = grid.getNumVoxels();
    std::vector<double> values(n);
    for (size_t i = 0; i < n; ++i) values[i] = 70.0 - 3.0 * static_cast<double>(i % 23);

    auto patient = makePatientWith(grid, {
        {"PTV", "TARGET", allVoxels(n), false},
        {"BODY", "EXTERNAL", allVoxels(n), true},
    });
    auto dose = makeDose(grid, values);

#ifdef _OPENMP
    const int maxThreads = omp_get_max_threads();
    if (maxThreads < 2) GTEST_SKIP() << "needs >1 OpenMP thread to test schedule independence";
    omp_set_num_threads(1);
#endif
    const auto single = PlanAnalysis::computeStats(dose, patient, grid, 45.0);
#ifdef _OPENMP
    omp_set_num_threads(maxThreads);
#endif
    const auto multi = PlanAnalysis::computeStats(dose, patient, grid, 45.0);

    ASSERT_EQ(single.size(), multi.size());
    for (size_t k = 0; k < single.size(); ++k) {
        const auto& a = single[k];
        const auto& b = multi[k];
        ASSERT_EQ(a.name, b.name);
        // Exact equality: these are counts and count-derived ratios, not sums in a different order.
        EXPECT_EQ(a.refIsoDoseVolumeCm3, b.refIsoDoseVolumeCm3) << a.name;
        EXPECT_EQ(a.halfRefIsoDoseVolumeCm3, b.halfRefIsoDoseVolumeCm3) << a.name;
        EXPECT_EQ(a.paddickCI, b.paddickCI) << a.name;
        EXPECT_EQ(a.r50, b.r50) << a.name;
        EXPECT_EQ(a.gradientIndex, b.gradientIndex) << a.name;
        EXPECT_EQ(a.doseGradientScore, b.doseGradientScore) << a.name;
        EXPECT_EQ(a.volumeCm3, b.volumeCm3) << a.name;
        EXPECT_EQ(a.integralDoseGyCm3, b.integralDoseGyCm3) << a.name;
    }
}

// ── Regression: the pre-existing fields must not move ────────────────────────────────────────
//
// The strings below are the hex-double rendering of EVERY pre-existing StructureDoseStats field for
// this fixture, captured by running the identical probe against the library built at HEAD (commit
// 3b450c8) before any change was made. Hex doubles are the exact bit pattern, so this is a
// bit-identity check, not a tolerance check. If any of these strings has to change, the change
// altered delivered statistics and needs a separate, justified re-baseline.
TEST(PlanQualityIndices, PreExistingFieldsAreBitIdenticalToHead) {
    Grid ct = makeBox(4, 3, 5, {1.5, 2.0, 3.0});
    ct.setOrigin({-10.0, 5.0, -20.0});
    const Grid dg = ct;

    auto patient = makePatientWith(ct, {
        {"PTV_test", "TARGET", allVoxels(60), false},
        {"BrainStem", "OAR", strided(60, 3), false},
    });

    // Flat dose-grid order is i + j*nx + k*nx*ny (nx=4, ny=3), matching DoseMatrix::at.
    std::vector<double> values(60);
    for (size_t k = 0; k < 5; ++k)
        for (size_t j = 0; j < 3; ++j)
            for (size_t i = 0; i < 4; ++i)
                values[i + j * 4 + k * 12] = 10.0 * i + 7.0 * j + 3.0 * k + 0.1234567891;
    DoseMatrix dose = makeDose(dg, values);

    const auto stats = PlanAnalysis::computeStats(dose, patient, dg, 47.5);
    ASSERT_EQ(stats.size(), 2u);

    // Same field order and same %a rendering as the HEAD probe, so the two outputs are directly
    // comparable line by line.
    std::ostringstream out;
    char buf[1024];
    for (const auto& s : stats) {
        const double sortedSum =
            std::accumulate(s.sortedDoses.begin(), s.sortedDoses.end(), 0.0);
        std::snprintf(buf, sizeof(buf),
                      "%s|%s|%zu|%zu|%a|%a|%a|%a|%a|%a|%a|%a|%a|%a|%a|%a|%a|%a|%a|%a|"
                      "sortedsum=%a|n=%zu\n",
                      s.name.c_str(), s.type.c_str(), s.numVoxels, s.totalStructureVoxels,
                      s.minDose, s.maxDose, s.meanDose, s.stdDose, s.d2, s.d5, s.d50, s.d95,
                      s.d98, s.v20, s.v40, s.v50, s.v60, s.conformityIndex, s.homogeneityIndex,
                      s.coveragePercent(), sortedSum, s.sortedDoses.size());
        out << buf;
    }
    const std::string expected =
        "PTV_test|TARGET|60|60|0x1.f9add37a756dfp-4|0x1.c0fcd6e9bd3abp+5|0x1.c1f9add37a752p+4|"
        "0x1.a820324cb1febp+3|0x1.a4aaeb649e826p+5|0x1.89633d5023a11p+5|0x1.c1f9add37a757p+4|"
        "0x1.c4b3841ab6a2bp+2|0x1.d4ec26edbf31p+1|0x1.1eaaaaaaaaaabp+6|0x1.5aaaaaaaaaaabp+4|"
        "0x1.4p+2|0x0p+0|0x1.1111111111111p-4|0x1.bd4e1df990a96p+0|0x1.9p+6|"
        "sortedsum=0x1.a5da12f642cddp+10|n=60\n"
        "BrainStem|OAR|20|20|0x1.f9add37a756dfp-4|0x1.50fcd6e9bd3abp+5|0x1.a5f9add37a755p+4|"
        "0x1.93be13f7dab0cp+3|0x1.47de1e97d1b5ap+5|0x1.3a300a1cf06dep+5|0x1.e1f9add37a757p+4|"
        "0x1.7c9a3b68a0789p+1|0x1.4371e77517fbp+0|0x1.2cp+6|0x1.4p+2|0x0p+0|0x0p+0|0x0p+0|"
        "0x0p+0|0x1.9p+6|sortedsum=0x1.07bc0ca42c895p+9|n=20\n";
    EXPECT_EQ(out.str(), expected)
        << "a pre-existing PlanAnalysis field moved; the delivered-dose statistics must not change";
}

// An OAR must not receive target-only indices: they would be meaningless and, worse, silently
// non-zero if the target predicate were widened.
TEST(PlanQualityIndices, TargetOnlyIndicesStayZeroForOrgansAtRisk) {
    const Grid grid = makeBox(1, 1, 8, {1.0, 1.0, 1.0});
    auto patient = makePatientWith(grid, {{"BrainStem", "OAR", allVoxels(8), false}});
    auto dose = makeDose(grid, std::vector<double>(8, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();
    EXPECT_DOUBLE_EQ(s.paddickCI, 0.0);
    EXPECT_DOUBLE_EQ(s.r50, 0.0);
    EXPECT_DOUBLE_EQ(s.gradientIndex, 0.0);
    EXPECT_DOUBLE_EQ(s.doseGradientScore, 0.0);
    EXPECT_DOUBLE_EQ(s.conformityIndex, 0.0);
    EXPECT_DOUBLE_EQ(s.homogeneityIndex, 0.0);
    // Volume and integral dose DO apply to an OAR.
    EXPECT_NEAR(s.volumeCm3, 0.008, 1e-12);
    EXPECT_NEAR(s.integralDoseGyCm3, 0.48, 1e-12);
}

// ── Fixture G1: CT grid COARSER than the dose grid ───────────────────────────────────────────
//
// This is the fixture that the mixed-lattice bug survived without. CT 1x1x4 at (1,1,2) mm ⇒
// 0.002 cm³ voxels, centres at z = 0, 2, 4, 6 mm. Dose grid 1x1x7 at (1,1,1) mm ⇒ 0.001 cm³
// voxels, centres at z = 0…6 mm, entirely inside the CT extent. Dose = 60 Gy everywhere, so the
// target is fully inside the reference isodose: coverage is 100 % and `conformityIndex` is 1.
//
// Nearest-neighbour rasterisation of the target onto the dose lattice (dose centre z → CT index
// round(z/2), and std::round breaks halves away from zero): z = 0,1,2,3,4,5,6 → CT indices
// 0,1,1,2,2,3,3 — every dose voxel lands on a target voxel, so the dose-lattice target mask is
// all 7 dose voxels.
//
//   V_TV      = 7 dose voxels  × 0.001 = 0.007 cm³
//   V_RI      = 7              × 0.001 = 0.007 cm³   (the whole dose grid is at 60 Gy)
//   V_TV,RI   = 7              × 0.001 = 0.007 cm³
//   V_50%     = 7              × 0.001 = 0.007 cm³
//   paddickCI = 0.007² / (0.007 · 0.007) = 1 exactly
//   R50       = 0.007 / 0.007 = 1
//   V_PI,i    = 0.007 at all nine levels, V_RI,i = 0.007 ⇒ GI = 9 × 1 = 9
//   DSC       = (7/7)^(1/3) = 1
//   volumeCm3 = 4 CT voxels × 0.002 = 0.008   (per-structure volume stays on the CT lattice)
//   integralDose = 4 × 60 × 0.002 = 0.48 Gy·cm³
//
// Measuring V_TV and V_TV,RI on the CT lattice instead gives V_TV = V_TV,RI = 4 × 0.002 = 0.008
// against V_RI = 0.007, i.e. paddickCI = 0.008/0.007 = 1.142857 > 1 and R50 = 0.007/0.008 = 0.875
// < 1 — the exact signature of the bug: a plan with 100 % coverage that is "more than perfectly
// conformal" and whose 50 % isodose volume is *smaller* than the target. Paddick's bound holds
// only because V_TV,RI ≤ min(V_TV, V_RI), which requires one lattice for all three volumes.
TEST(PlanQualityIndices, CoarseCtGridKeepsPaddickBoundedAndR50AtLeastOne) {
    const Grid ct = makeBox(1, 1, 4, {1.0, 1.0, 2.0});
    const Grid dg = makeBox(1, 1, 7, {1.0, 1.0, 1.0});
    auto patient = makePatientWith(ct, {{"PTV", "TARGET", allVoxels(4), false}});
    auto dose = makeDose(dg, std::vector<double>(7, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, dg, 60.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    // The premise: the target really is fully covered, so the bounds must hold.
    ASSERT_EQ(s.numVoxels, 4u);
    ASSERT_DOUBLE_EQ(s.conformityIndex, 1.0);

    // The bounds, asserted independently of the exact values.
    EXPECT_LE(s.paddickCI, 1.0 + 1e-12)
        << "Paddick's CI cannot exceed 1 when the target is inside the reference isodose; "
        << "a value above 1 means the three volumes were measured on different lattices";
    EXPECT_GE(s.r50, 1.0 - 1e-12)
        << "the 50 % isodose volume cannot be smaller than a target it fully contains";

    // And the exact dose-lattice values.
    EXPECT_NEAR(s.paddickCI, 1.0, 1e-12);
    EXPECT_NEAR(s.r50, 1.0, 1e-12);
    EXPECT_NEAR(s.gradientIndex, 9.0, 1e-12);
    EXPECT_NEAR(s.doseGradientScore, 1.0, 1e-12);
    EXPECT_NEAR(s.refIsoDoseVolumeCm3, 0.007, 1e-12);
    EXPECT_NEAR(s.halfRefIsoDoseVolumeCm3, 0.007, 1e-12);
    // Per-structure volume and integral dose stay on the CT sampling (see StructureDoseStats).
    EXPECT_NEAR(s.volumeCm3, 0.008, 1e-12);
    EXPECT_NEAR(s.integralDoseGyCm3, 0.48, 1e-12);
}

// ── Fixture G: coarser dose grid than CT grid ────────────────────────────────────────────────
//
// CT 1x1x8 at (1,1,1) mm ⇒ 0.001 cm³ voxels. Dose grid 1x1x4 at (1,1,2) mm ⇒ 0.002 cm³ voxels,
// whose centres sit at CT z = 0, 2, 4, 6 mm. Dose = {60, 60, 0, 0}. Target = CT voxels 0…3
// (centres z = 0, 1, 2, 3 mm → dose-grid fractional z = 0, 0.5, 1.0, 1.5).
//
// Trilinear samples at those CT centres: 60, 60, 60, and 30 (halfway between dose voxel 1 at
// 60 Gy and dose voxel 2 at 0 Gy). Those are the Dx/Vx samples and stay on the CT lattice:
//   volumeCm3    = 4 × 0.001 = 0.004
//   integralDose = (60+60+60+30) × 0.001 = 0.21 Gy·cm³
//
// The CI-family volumes are counted on the DOSE lattice. Resampling the CT target mask onto it
// (dose centre z → nearest CT index round(z/2)) gives dose voxels 0 (CT z=0, in mask) and 1
// (CT z=2, in mask); dose voxels 2 and 3 map to CT z = 4 and 6, outside the mask.
//   V_TV    = 2 dose voxels × 0.002 = 0.004 cm³
//   V_RI    (dose >= 60)  = 2 × 0.002 = 0.004 cm³
//   V_TV,RI = 2 × 0.002 = 0.004 cm³   (both target dose voxels are at 60 Gy)
//   paddickCI = 0.004² / (0.004 · 0.004) = 1
//   V_50% (dose >= 30) = 2 dose voxels = 0.004 ⇒ R50 = 0.004 / 0.004 = 1
//   The two 60 Gy dose voxels clear EVERY threshold down to 12 Gy, so V_RI,i = V_PI,i = 0.004 at
//   all nine levels ⇒ GI = 9 × 1 = 9;  DSC = (0.004/0.004)^(1/3) = 1
//
// This fixture is the mirror image of G1 (dose coarser than CT) and catches the complementary
// mistake: using the CT voxel volume for the dose-lattice counts gives V_TV = 2 × 0.001 = 0.002
// and hence paddickCI = 0.5, R50 = 2 and V_RI ≠ V_TV.
TEST(PlanQualityIndices, CoarseDoseGridResamplesTargetOntoDoseLattice) {
    const Grid ct = makeBox(1, 1, 8, {1.0, 1.0, 1.0});
    const Grid dg = makeBox(1, 1, 4, {1.0, 1.0, 2.0});
    auto patient = makePatientWith(ct, {{"PTV", "TARGET", {0, 1, 2, 3}, false}});
    auto dose = makeDose(dg, {60.0, 60.0, 0.0, 0.0});

    const auto stats = PlanAnalysis::computeStats(dose, patient, dg, 60.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    ASSERT_EQ(s.sortedDoses.size(), 4u);
    EXPECT_NEAR(s.paddickCI, 1.0, 1e-12);
    EXPECT_NEAR(s.r50, 1.0, 1e-12);
    EXPECT_NEAR(s.gradientIndex, 9.0, 1e-12);
    EXPECT_NEAR(s.doseGradientScore, 1.0, 1e-12);
    EXPECT_NEAR(s.refIsoDoseVolumeCm3, 0.004, 1e-12);
    EXPECT_NEAR(s.halfRefIsoDoseVolumeCm3, 0.004, 1e-12);
    EXPECT_NEAR(s.volumeCm3, 0.004, 1e-12);
    EXPECT_NEAR(s.integralDoseGyCm3, 0.21, 1e-12);
}

// ── Fixture H: the aggregate reports the DOSE-LATTICE target volume, not the CT one ───────────
//
// CT 6x5x7 at (1.5, 2.0, 3.0) mm ⇒ 9.0 mm³ voxels, 210 voxels, extent 9 x 10 x 21 mm.
// Dose grid 9x8x10 at (1.0, 1.25, 2.5) mm ⇒ 3.125 mm³ voxels, 720 voxels, extent 9 x 10 x 25 mm.
// Both origins at (0,0,0); dose centres sit at (i+0.5, j+0.5, k+0.5)·spacing, CT centres at
// (i+0.5)·1.5 etc. Dose = 60 Gy everywhere, prescription 60 Gy, target = the whole CT grid.
//
// The two volumes genuinely DIFFER here, which is the entire point of the fixture:
//   volumeCm3              = 210 CT voxels × 9.0 mm³  = 1890 mm³ = 1.890 cm³
//   targetVolumeDoseGridCm3 = 576 dose voxels × 3.125 mm³ = 1800 mm³ = 1.800 cm³
// The dose grid extends 4 mm past the CT in z, and the nearest-neighbour preimage of the CT mask
// covers 8 of the 10 dose slices (dose slice centres at z = 1.25, 3.75, … 23.75 mm round to CT
// slices 0…6 for the first eight and to CT slice 7's neighbour — i.e. out of range — for the last
// two), while x and y tile exactly. 9 × 8 × 8 = 576.
//
// The dose grid is 60 Gy EVERYWHERE, including the 4 mm it extends past the CT in z, so the
// grid-wide isodose volumes are the whole dose grid while the target volumes are its 576-voxel
// intersection with the CT mask. Hand-counted in dose voxels:
//   V_TV = V_TV,RI = 576        V_RI = V_50% = 720
//   paddickCI = 576² / (576 · 720) = 0.8
//   r50       = 720 / 576 = 1.25
//   GI        = Σ over the nine levels of V_RI,i / V_PI,i = 9 × (720/576) = 11.25
//   DSC       = (720/720)^(1/3) = 1
//   coverage (conformityIndex) = 1: every CT sample of the target is at 60 Gy
//
// Asserting the aggregate's targetVolumeDoseGridCm3 pins the field the CI family is built from.
// Substituting `volumeCm3` for it — which is arithmetically plausible and leaves every RATIO above
// untouched, because the same substitution would have to be made in the numerator and denominator
// too — survives a test that only checks the ratios. It moves THIS number from 1.800 to 1.890.
TEST(PlanQualityIndices, AggregateReportsDoseLatticeTargetVolumeNotCtVolume) {
    const Grid ct = makeBox(6, 5, 7, {1.5, 2.0, 3.0});
    const Grid dg = makeBox(9, 8, 10, {1.0, 1.25, 2.5});
    auto patient = makePatientWith(ct, {
        {"PTV", "TARGET", allVoxels(210), false},
        {"BODY", "EXTERNAL", allVoxels(210), true},
    });
    auto dose = makeDose(dg, std::vector<double>(720, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, dg, 60.0);
    const auto* p = find(stats, "PTV");
    ASSERT_NE(p, nullptr);
    EXPECT_NEAR(p->volumeCm3, 1.890, 1e-9) << "CT-sampled volume: 210 × 9.0 mm³";
    EXPECT_NEAR(p->targetVolumeDoseGridCm3, 1.800, 1e-9) << "dose-lattice volume: 576 × 3.125 mm³";
    EXPECT_NE(p->volumeCm3, p->targetVolumeDoseGridCm3)
        << "the fixture must keep the two lattices distinguishable or it cannot pin the field";

    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    ASSERT_TRUE(q.valid);
    EXPECT_EQ(q.targetName, "PTV");
    EXPECT_NEAR(q.targetVolumeCm3, 1.890, 1e-9);
    EXPECT_NEAR(q.targetVolumeDoseGridCm3, 1.800, 1e-9)
        << "the aggregate must carry the volume the CI family was actually counted on";
    EXPECT_NEAR(q.paddickCI, 0.8, 1e-12);
    EXPECT_NEAR(q.r50, 1.25, 1e-12);
    EXPECT_NEAR(q.gradientIndex, 11.25, 1e-12);
    EXPECT_NEAR(q.doseGradientScore, 1.0, 1e-12);
}

// ── Fixture I: an OAR can never become the aggregate's target ────────────────────────────────
//
// 4x4x4 dose grid, 1 mm³ voxels. Every voxel is 5 Gy — below every isodose threshold from 60 down
// to 12 Gy — so NO structure has a single non-zero index. SmallPTV is 8 voxels, HugeOAR is 48
// (six times larger), BODY is all 64.
//
// The selection question this fixture asks is "which structures are even eligible to be the
// target?". Answering it with "any structure whose indices were attempted" (i.e. treating the
// target-only gate as always true) makes HugeOAR the largest eligible structure and the aggregate
// reports an OAR as the plan's target. Answering it with "a structure that has a dose-lattice
// target footprint" — which only the target branch ever fills — keeps SmallPTV selected.
//
// Both answers produce valid == true and targetWellCovered == false here, so the discriminating
// assertion is the NAME, and the numbers behind it: SmallPTV's volumes are 0.008 cm³ on both
// lattices, HugeOAR's would be 0.048 / 0.
TEST(PlanQualityIndices, LargeOarNeverBecomesTheAggregateTargetWhenNothingIsCovered) {
    const Grid grid = makeBox(4, 4, 4, {1.0, 1.0, 1.0});
    std::vector<size_t> small;
    for (size_t i = 0; i < 8; ++i) small.push_back(i);
    std::vector<size_t> oar;
    for (size_t i = 0; i < 48; ++i) oar.push_back(i);
    auto patient = makePatientWith(grid, {
        {"SmallPTV", "TARGET", small, false},
        {"HugeOAR", "OAR", oar, false},
        {"BODY", "EXTERNAL", allVoxels(64), true},
    });
    auto dose = makeDose(grid, std::vector<double>(64, 5.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const auto* o = find(stats, "HugeOAR");
    const auto* t = find(stats, "SmallPTV");
    ASSERT_NE(o, nullptr);
    ASSERT_NE(t, nullptr);
    // The OAR is the larger structure and has no dose-lattice footprint; the target has one.
    EXPECT_GT(o->volumeCm3, t->volumeCm3);
    EXPECT_DOUBLE_EQ(o->targetVolumeDoseGridCm3, 0.0);
    EXPECT_NEAR(t->targetVolumeDoseGridCm3, 0.008, 1e-12);

    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    ASSERT_TRUE(q.valid);
    EXPECT_EQ(q.targetName, "SmallPTV")
        << "an OAR larger than every target must not be selected as the plan's target";
    EXPECT_FALSE(q.targetWellCovered) << "5 Gy against a 60 Gy prescription is not coverage";
    EXPECT_NEAR(q.targetVolumeCm3, 0.008, 1e-12);
    EXPECT_NEAR(q.targetVolumeDoseGridCm3, 0.008, 1e-12);
}

// A plan where no voxel anywhere reaches even 20 % of the prescription has indices that are all
// legitimately ZERO — not indices that failed to be measured. It must be reported and flagged, not
// reported as "unavailable": an absence hides a badly-flagged target, a flag does not.
TEST(PlanQualityIndices, ZeroDosePlanIsReportedAndFlaggedRatherThanAbsent) {
    const Grid grid = makeBox(3, 3, 3, {1.0, 1.0, 1.0});
    auto patient = makePatientWith(grid, {
        {"PTV", "TARGET", allVoxels(27), false},
        {"BODY", "EXTERNAL", allVoxels(27), true},
    });
    auto dose = makeDose(grid, std::vector<double>(27, 0.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, grid, 60.0);
    const auto& s = stats.front();
    EXPECT_DOUBLE_EQ(s.paddickCI, 0.0);
    EXPECT_DOUBLE_EQ(s.r50, 0.0);
    EXPECT_DOUBLE_EQ(s.gradientIndex, 0.0);
    // Measurable, just zero: the dose lattice CAN resolve this target.
    EXPECT_TRUE(s.indicesUnavailableReason.empty());
    EXPECT_NEAR(s.targetVolumeDoseGridCm3, 0.027, 1e-12);

    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    EXPECT_TRUE(q.valid) << "a zero-dose plan must not be reported as unavailable";
    EXPECT_EQ(q.targetName, "PTV");
    EXPECT_FALSE(q.targetWellCovered);
    EXPECT_TRUE(q.note.empty()) << "the note is for unmeasurable aggregates, not for bad ones";
    EXPECT_DOUBLE_EQ(q.paddickCI, 0.0);
}

// ── Fixture J: a target thinner than the dose voxels is LOUD, never a silent zero ─────────────
//
// CT 10x10x8 at (1,1,1) mm; dose 5x5x4 at (2,2,2) mm. Dose slice centres sit at z = 1, 3, 5, 7 mm
// in *dose-local* terms, i.e. at patient z = 0, 2, 4, 6 mm, which round to CT slices 0, 2, 4, 6.
// Because the dose spacing is an exact multiple of the CT spacing, only ONE residue class of CT
// indices is reachable: the map runs from the dose grid's side, so it visits CT slices 0, 2, 4, 6
// and nothing else.
//
//   target = the single CT slice z = 3 (100 CT voxels, 0.100 cm³), entirely inside the dose grid
//     and entirely at 60 Gy ⇒ coverage 100 %, conformityIndex 1.
//     Nearest-neighbour resampling finds NO dose voxel whose centre maps to CT slice 3. Note the
//     mechanism: the dose centres land on patient z = 0, 2, 4, 6 — exactly on even CT centres — so
//     NO TIE OCCURS AT ALL here; odd CT slices are unreachable by ALIASING. (A tie needs the two
//     origins offset by half a CT step; only then does std::round's away-from-zero rule decide which
//     class wins — and "away from zero" is a direction in index space, not "downward".)
//     So V_TV = 0 and paddickCI/r50/GI would all
//     come out 0: "a plan with no conformity at all", when the truth is "not measurable here".
//   target = the single CT slice z = 4 (a dose plane) ⇒ 25 dose voxels, V_TV = 0.200 cm³.
//
// The second case also shows the quantisation that no flag can remove: a 1 mm slice is reported as
// a 2 mm dose slab, so V_TV is OVERstated by 2×; a 3 mm slice spanning CT z = 3…5 is reported as
// the same single 2 mm slab and UNDERstated by 1.5×. Both are inherent to nearest-neighbour on a
// coarser lattice; only the fully-empty case is detectable, and only that one is flagged.
TEST(PlanQualityIndices, TargetThinnerThanTheDoseVoxelsIsFlaggedNotSilentlyZero) {
    const Grid ct = makeBox(10, 10, 8, {1.0, 1.0, 1.0});
    const Grid dg = makeBox(5, 5, 4, {2.0, 2.0, 2.0});
    auto slabAt = [&](size_t k) {
        std::vector<size_t> v;
        for (size_t j = 0; j < 10; ++j)
            for (size_t i = 0; i < 10; ++i) v.push_back(i + j * 10 + k * 100);
        return v;
    };
    auto patient = makePatientWith(ct, {
        {"PTV", "TARGET", slabAt(3), false},
        {"BODY", "EXTERNAL", allVoxels(800), true},
    });
    auto dose = makeDose(dg, std::vector<double>(100, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, dg, 60.0);
    const auto* s = find(stats, "PTV");
    ASSERT_NE(s, nullptr);

    // The target is real, sampled and fully covered — the indices are what failed.
    EXPECT_EQ(s->numVoxels, 100u);
    EXPECT_NEAR(s->volumeCm3, 0.100, 1e-12);
    EXPECT_NEAR(s->conformityIndex, 1.0, 1e-12);
    EXPECT_DOUBLE_EQ(s->targetVolumeDoseGridCm3, 0.0);
    EXPECT_DOUBLE_EQ(s->paddickCI, 0.0);

    EXPECT_FALSE(s->indicesUnavailableReason.empty())
        << "an empty dose-lattice mask for a non-empty target must name itself";
    EXPECT_NE(s->indicesUnavailableReason.find("thinner than the dose voxels"), std::string::npos)
        << "the reason must say what happened, not just that something is wrong: "
        << s->indicesUnavailableReason;

    // The aggregate must not claim the plan "needs one target with indices" — the target HAS
    // indices, they were zeroed. It must name the grid instead.
    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    EXPECT_FALSE(q.valid);
    EXPECT_FALSE(q.note.empty());
    EXPECT_EQ(q.note.find("needs one target with indices"), std::string::npos)
        << "the generic reason sends the reader looking for a missing structure: " << q.note;
    EXPECT_NE(q.note.find("PTV"), std::string::npos) << "the note must name the target: " << q.note;
    EXPECT_NE(q.note.find("thinner than the dose voxels"), std::string::npos) << q.note;

    // And it must reach the printed surface rather than living only in the struct.
    std::ostringstream os;
    PlanAnalysis::print(stats, os);
    PlanAnalysis::printPlanQualityIndices(q, os);
    EXPECT_NE(os.str().find("thinner than the dose voxels"), std::string::npos)
        << "the reason must be printed, not only stored";
}

// The same geometry with the target ON a dose plane: measurable, and measurable WRONG by 2×.
// This is the thin-but-non-empty case — no flag is raised (correctly: the indices exist), but the
// test pins the quantisation so that a future "fix" that silently changes the footprint cannot
// pass unnoticed.
TEST(PlanQualityIndices, ThinTargetOnADosePlaneIsMeasurableButQuantisedToWholeDoseSlices) {
    const Grid ct = makeBox(10, 10, 8, {1.0, 1.0, 1.0});
    const Grid dg = makeBox(5, 5, 4, {2.0, 2.0, 2.0});
    auto slabAt = [&](size_t k) {
        std::vector<size_t> v;
        for (size_t j = 0; j < 10; ++j)
            for (size_t i = 0; i < 10; ++i) v.push_back(i + j * 10 + k * 100);
        return v;
    };
    auto patient = makePatientWith(ct, {
        {"PTV", "TARGET", slabAt(4), false},
        {"BODY", "EXTERNAL", allVoxels(800), true},
    });
    auto dose = makeDose(dg, std::vector<double>(100, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, dg, 60.0);
    const auto* s = find(stats, "PTV");
    ASSERT_NE(s, nullptr);

    EXPECT_TRUE(s->indicesUnavailableReason.empty())
        << "a measurable thin target must not be flagged; only the empty case is";
    // 25 dose voxels × 8 mm³ = 0.200 cm³ against a true 0.100 cm³: overstated 2×.
    EXPECT_NEAR(s->targetVolumeDoseGridCm3, 0.200, 1e-12);
    EXPECT_NEAR(s->volumeCm3, 0.100, 1e-12);
    EXPECT_NEAR(s->paddickCI, 0.25, 1e-12);
    EXPECT_NEAR(s->r50, 4.0, 1e-12);
    EXPECT_NEAR(s->gradientIndex, 36.0, 1e-12);
    EXPECT_GE(s->r50, 1.0) << "R50 keeps its bound even when V_TV is quantised upward";
}

// A thin target that straddles a dose plane is UNDERstated by the same mechanism: CT slices 3, 4
// and 5 (3 mm of real target) still claim only the dose slice whose centre rounds to slice 4, so
// V_TV = 0.200 cm³ against a true 0.300 cm³. Non-empty, therefore unflagged — which is exactly why
// the header documents the quantisation instead of claiming the flag covers thin targets.
TEST(PlanQualityIndices, ThinTargetSpanningADosePlaneUnderstatesItsDoseLatticeVolume) {
    const Grid ct = makeBox(10, 10, 8, {1.0, 1.0, 1.0});
    const Grid dg = makeBox(5, 5, 4, {2.0, 2.0, 2.0});
    std::vector<size_t> slab;
    for (size_t k = 3; k <= 5; ++k)
        for (size_t j = 0; j < 10; ++j)
            for (size_t i = 0; i < 10; ++i) slab.push_back(i + j * 10 + k * 100);

    auto patient = makePatientWith(ct, {
        {"PTV", "TARGET", slab, false},
        {"BODY", "EXTERNAL", allVoxels(800), true},
    });
    auto dose = makeDose(dg, std::vector<double>(100, 60.0));

    const auto stats = PlanAnalysis::computeStats(dose, patient, dg, 60.0);
    const auto* s = find(stats, "PTV");
    ASSERT_NE(s, nullptr);
    EXPECT_NEAR(s->volumeCm3, 0.300, 1e-12);
    EXPECT_NEAR(s->targetVolumeDoseGridCm3, 0.200, 1e-12)
        << "V_TV is quantised to whole dose slices and can be understated, not only overstated";
    EXPECT_TRUE(s->indicesUnavailableReason.empty());
}

// ── Reason strings reach the GUI, so they must be ASCII ───────────────────────────────────────
//
// `PlanQualityIndices::note` and `StructureDoseStats::indicesUnavailableReason` are BUILT in
// core/workflow but RENDERED by the GUI: DoseStatsPanel passes `q.note` straight to
// `ImGui::TextDisabled`, and the per-structure reason goes into the `Note` column. The application's
// only font is ProggyClean via `AddFontDefault`, whose coverage is 0x0020-0x00FF; anything outside
// that range draws as '?'. So a string produced here is exactly the case the src/gui source scan
// CANNOT see — the literal lives in a different module — and an em dash slipped into one of these
// notes would silently mangle the sentence that explains why a target has no indices.
//
// All four `note` branches are exercised, plus the per-structure reason, by constructing the stats
// directly (these are plain data; no geometry is needed to reach a branch).
TEST(PlanQualityIndices, ReasonStringsReachTheGuiAsAscii) {
    auto asciiOnly = [](const std::string& s) {
        for (size_t i = 0; i < s.size(); ++i)
            if (static_cast<unsigned char>(s[i]) >= 0x80) return false;
        return true;
    };
    auto target = [](const std::string& name) {
        StructureDoseStats s;
        s.name = name;
        s.type = "TARGET";
        s.numVoxels = 10;
        s.volumeCm3 = 1.0;
        s.targetVolumeDoseGridCm3 = 0.5;   // "this CI family was measured"
        s.conformityIndex = 1.0;
        return s;
    };
    auto body = [](const std::string& name, const std::string& source) {
        StructureDoseStats s;
        s.name = name;
        s.type = "EXTERNAL";
        s.numVoxels = 100;
        s.volumeCm3 = 100.0;
        s.bodySource = source;
        return s;
    };
    auto check = [&](const std::vector<StructureDoseStats>& stats, const char* branch) {
        const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
        EXPECT_FALSE(q.note.empty()) << "branch " << branch << " produced no note";
        EXPECT_TRUE(asciiOnly(q.note)) << "branch " << branch
                                       << " note carries a non-ASCII codepoint, which the GUI font "
                                          "renders as '?': "
                                       << q.note;
    };

    // 1. Body provenance conflict.
    check({target("PTV"), body("EXTERNAL", "imported-external"),
           body("BODY", "generated-body")}, "provenance conflict");
    // 2. No body at all.
    check({target("PTV")}, "no body");
    // 3. Unmeasurable target: reason set, dose-lattice volume zero.
    {
        auto t = target("PTV_thin");
        t.targetVolumeDoseGridCm3 = 0.0;
        t.indicesUnavailableReason =
            "target thinner than the dose voxels along one axis - conformity indices "
            "not measurable on this grid";
        EXPECT_TRUE(asciiOnly(t.indicesUnavailableReason))
            << "the per-structure reason feeds the GUI Note column directly";
        check({t, body("EXTERNAL", "imported-external")}, "unmeasurable target");
    }
    // 4. Generic: a measured-looking target is absent, body present.
    {
        StructureDoseStats t = target("PTV_zero");
        t.targetVolumeDoseGridCm3 = 0.0;   // never entered the CI-family branch
        check({t, body("EXTERNAL", "imported-external")}, "generic");
    }

    // And the REAL producer, not a hand-written copy: the thin-target fixture's reason must itself
    // be ASCII, since that string is the one that actually reaches the panel.
    {
        const Grid ct = makeBox(10, 10, 8, {1.0, 1.0, 1.0});
        const Grid dg = makeBox(5, 5, 4, {2.0, 2.0, 2.0});
        std::vector<size_t> slab;
        for (size_t j = 0; j < 10; ++j)
            for (size_t i = 0; i < 10; ++i) slab.push_back(i + j * 10 + 3 * 100);
        auto patient = makePatientWith(ct, {
            {"PTV", "TARGET", slab, false},
            {"BODY", "EXTERNAL", allVoxels(800), true},
        });
        auto dose = makeDose(dg, std::vector<double>(100, 60.0));
        const auto stats = PlanAnalysis::computeStats(dose, patient, dg, 60.0);
        const auto* s = find(stats, "PTV");
        ASSERT_NE(s, nullptr);
        ASSERT_FALSE(s->indicesUnavailableReason.empty());
        EXPECT_TRUE(asciiOnly(s->indicesUnavailableReason))
            << s->indicesUnavailableReason;
        EXPECT_TRUE(asciiOnly(
            PlanAnalysis::computePlanQualityIndices(stats, 60.0, false).note));
    }
}

// ── Equivalence: the source-driven resample must reproduce the engine's map exactly ───────────
//
// `resampleTargetMaskOntoDoseGrid` replaces a whole-dose-grid scan with a walk over the mask's own
// voxels, so it is only usable in the reporting path if it returns the SAME dose-index set that
// `Grid::resampleMaskNearestToGrid` returns — the map `PencilBeamEngine` rasterises its target
// footprint with, and therefore the map the canonical dose anchors were recorded against. A set
// difference here would silently move every CI/R50/GI fixture in this file.
//
// The families below are chosen for where a separable per-axis preimage is most likely to be
// wrong, not for realism:
//   * dose spacing an exact integer multiple of the CT spacing — only one residue class of CT
//     indices is reachable, and when the origins are offset by half a CT step an exact TIE decides
//     which class wins; a one-ulp difference in the transform flips it;
//   * CT coarser than dose — the preimage of one CT voxel is a long run that is NOT centred on the
//     dose voxel nearest the CT centre (an earlier seed-and-walk version got this wrong);
//   * irrational spacing ratios and non-zero, differently-signed origins;
//   * masks that are disjoint from the dose grid (both maps must agree on EMPTY);
//   * an oblique ImageOrientationPatient, where the map is genuinely non-separable and the fast
//     path must DECLINE and defer to the reference rather than approximate it.
// Compared as sets: the reference emits dose-grid order, the fast path mask order.
//
// ANTI-VACUITY, and how it is actually observed. `fastPathApplies` below REIMPLEMENTS the guard
// predicate, so on its own it proves only what the test THINKS should have happened — it cannot see
// which branch ran. The observable signal is the ORDER: `Grid::resampleMaskNearestToGrid` loops the
// dose grid tx-then-ty-then-tz and therefore ALWAYS returns ascending flat indices, while the fast
// path emits in mask order. So a raw result that is NOT ascending is positive evidence that the fast
// path ran, and `observedFastPath` counts exactly those cases. Deleting the fast path and routing
// everything to the reference — the mutation this exists to catch — makes every result ascending and
// drives that count to zero.
//
// What this does NOT claim to cover: the guard THRESHOLD itself. Moving the cost guard's bound up or
// down changes which branch a case takes, never what either branch returns (both are exact and agree
// voxel for voxel), so no equivalence assertion can see it and none is written to. That is the right
// outcome for a pure performance decision — it is stated here so the absence of coverage reads as a
// deliberate scope limit rather than an oversight. The guard's real requirement is that it never
// declines a case the fast path would handle, and that is what the cohort timings in docs/core.md
// are for.
TEST(PlanQualityIndices, ResampleMatchesTheEngineMappingOnRandomisedGrids) {
    auto asSet = [](std::vector<size_t> v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        return v;
    };
    // What the guard PREDICTS, used only to bucket the families (fast vs declined, and oblique).
    // The branch that actually ran is observed separately, via emission order — see above.
    auto fastPathApplies = [](const Grid& ct, const Grid& dg, size_t maskSize) {
        const auto cs = ct.getSpacing(), ds = dg.getSpacing();
        const Vec3 kI{1.0, 0.0, 0.0}, kJ{0.0, 1.0, 0.0};
        if (ct.getRowDirection() != kI || ct.getColumnDirection() != kJ ||
            dg.getRowDirection() != kI || dg.getColumnDirection() != kJ) return false;
        double emissionFactor = 1.0;
        for (size_t a = 0; a < 3; ++a) {
            if (cs[a] == 0.0 || ds[a] == 0.0) return false;
            emissionFactor *= std::max(1.0, std::abs(cs[a] / ds[a]));
        }
        return emissionFactor * static_cast<double>(maskSize) <=
               static_cast<double>(dg.getNumVoxels());
    };

    std::mt19937_64 rng(20261215);
    int cases = 0, fastCases = 0, nonEmptyCases = 0, fastNonEmptyCases = 0;
    int observedFastPath = 0;   // cases where the fast path is PROVEN to have run

    auto check = [&](const Grid& ct, const Grid& dg, const std::vector<size_t>& mask,
                     const char* family) {
        if (mask.empty() || ct.getNumVoxels() == 0 || dg.getNumVoxels() == 0) return;
        ++cases;
        const bool tookFast = fastPathApplies(ct, dg, mask.size());
        if (tookFast) ++fastCases;
        const auto fast = asSet(PlanAnalysis::resampleTargetMaskOntoDoseGrid(ct, dg, mask));
        const auto refRaw = Grid::resampleMaskNearestToGrid(ct, dg, mask);
        const auto ref = asSet(refRaw);
        // No duplicates in the fast path's output: the bitmap dedupe must hold.
        const auto raw = PlanAnalysis::resampleTargetMaskOntoDoseGrid(ct, dg, mask);
        EXPECT_EQ(raw.size(), fast.size()) << "duplicate dose index in family " << family;
        EXPECT_EQ(fast, ref) << "family " << family << ": dose-index set differs from the engine map";
        if (!ref.empty()) ++nonEmptyCases;
        // Jointly conditioned: a change that routed every INTERESTING case to the reference while
        // keeping the fast path only for empty results would satisfy `fastCases` and `nonEmptyCases`
        // separately and still prove nothing. Only a case that both took the fast path AND produced
        // a non-empty set exercises the equivalence at all.
        if (tookFast && !ref.empty()) ++fastNonEmptyCases;

        // ── Observation, not prediction ──────────────────────────────────────────────────────
        // The reference scans the dose grid, so its output is ascending BY CONSTRUCTION. Pin that
        // first: the whole order-based observation below rests on it, and if the reference ever
        // stops emitting dose-grid order the signal becomes meaningless rather than wrong.
        EXPECT_TRUE(std::is_sorted(refRaw.begin(), refRaw.end()))
            << "family " << family << ": the reference no longer emits dose-grid order — the "
               "order-based fast-path observation in this test is now vacuous";
        // A result that is NOT ascending can only come from the fast path (it emits in mask order,
        // and the masks fed in shuffled order make that visible). This is one-sided evidence — an
        // ascending result is ambiguous — which is exactly why it is counted rather than assumed.
        if (raw.size() >= 2 && !std::is_sorted(raw.begin(), raw.end())) ++observedFastPath;
    };

    std::uniform_int_distribution<int> dim(1, 12);
    std::uniform_real_distribution<double> sp(0.4, 3.5), off(-25.0, 25.0);

    for (int trial = 0; trial < 260; ++trial) {
        Grid ct, dg;
        std::string family = "free";
        switch (trial % 5) {
        case 0: {   // free-form: arbitrary spacings, arbitrary origins
            ct.setDimensions(dim(rng), dim(rng), dim(rng));
            ct.setSpacing(sp(rng), sp(rng), sp(rng));
            ct.setOrigin({off(rng), off(rng), off(rng)});
            dg.setDimensions(dim(rng), dim(rng), dim(rng));
            dg.setSpacing(sp(rng), sp(rng), sp(rng));
            dg.setOrigin({off(rng), off(rng), off(rng)});
            break;
        }
        case 1: {   // tie-heavy: dose spacing an exact integer multiple of CT spacing
            const double b = sp(rng);
            std::uniform_int_distribution<int> mult(1, 4);
            ct.setDimensions(dim(rng), dim(rng), dim(rng));
            ct.setSpacing(b, b * 1.5, b * 0.5);
            ct.setOrigin({off(rng), off(rng), off(rng)});
            dg.setDimensions(dim(rng), dim(rng), dim(rng));
            dg.setSpacing(b * mult(rng), b * 1.5 * mult(rng), b * 0.5 * mult(rng));
            dg.setOrigin({off(rng), off(rng), off(rng)});
            family = "integer-multiple (ties)";
            break;
        }
        case 2: {   // overlapping grids with integer ratios: ties AND non-empty results
            const double b = sp(rng);
            std::uniform_int_distribution<int> mult(1, 4);
            std::uniform_real_distribution<double> near(0.0, 3.0);
            ct.setDimensions(dim(rng), dim(rng), dim(rng));
            ct.setSpacing(b, b * 1.5, b * 0.5);
            ct.setOrigin({near(rng), -near(rng), near(rng)});
            dg.setDimensions(dim(rng), dim(rng), dim(rng));
            dg.setSpacing(b * mult(rng), b * 1.5 * mult(rng), b * 0.5 * mult(rng));
            dg.setOrigin({-near(rng), near(rng), -near(rng)});
            family = "overlapping integer-multiple";
            break;
        }
        case 3: {   // CT coarser than dose: long, off-centre preimage runs
            const double b = sp(rng);
            std::uniform_int_distribution<int> mult(2, 6), small(2, 5), big(6, 14);
            std::uniform_real_distribution<double> near(0.0, 2.0);
            ct.setDimensions(small(rng), small(rng), small(rng));
            ct.setSpacing(b, b * 1.3, b * 0.7);
            ct.setOrigin({near(rng), near(rng), near(rng)});
            dg.setDimensions(big(rng), big(rng), big(rng));
            dg.setSpacing(b / mult(rng), b * 1.3 / mult(rng), b * 0.7 / mult(rng));
            dg.setOrigin({-near(rng), -near(rng), -near(rng)});
            family = "CT coarser than dose";
            break;
        }
        default: {  // oblique: the fast path must decline and defer
            ct.setDimensions(dim(rng), dim(rng), dim(rng));
            ct.setSpacing(sp(rng), sp(rng), sp(rng));
            ct.setOrigin({off(rng), off(rng), off(rng)});
            const double c = sp(rng) / 3.5;   // in (0.11, 1.0)
            ct.setImageOrientation({1.0, 0.0, 0.0, c, std::sqrt(1.0 - c * c), 0.0});
            dg.setDimensions(dim(rng), dim(rng), dim(rng));
            dg.setSpacing(sp(rng), sp(rng), sp(rng));
            dg.setOrigin({off(rng), off(rng), off(rng)});
            dg.setImageOrientation({1.0, 0.0, 0.0, c, std::sqrt(1.0 - c * c), 0.0});
            family = "oblique orientation";
            break;
        }
        }

        std::uniform_real_distribution<double> u(0.0, 1.0);
        for (int variant = 0; variant < 4; ++variant) {
            std::vector<size_t> mask;
            if (variant == 2) {
                mask = allVoxels(ct.getNumVoxels());
            } else if (variant == 3) {
                // SHUFFLED mask order. The fast path emits in MASK order, so the order signal that
                // proves it ran is one-sided: an ascending result is ambiguous, not a refutation.
                // Do not read an ascending mask as a silent signal, though — the CT->dose map is not
                // order-preserving in general (different dimensions, spacings and origins), so the
                // ascending masks elsewhere in this sweep already fire the signal. What shuffling
                // adds is coverage of the cases where the map HAPPENS to preserve order — there,
                // mask order and dose order coincide and only a shuffled mask separates the two
                // paths. Equivalence is a set comparison, so shuffling cannot change what is
                // asserted about the contents.
                const double frac = 0.35;
                for (size_t i = 0; i < ct.getNumVoxels(); ++i)
                    if (u(rng) < frac) mask.push_back(i);
                std::shuffle(mask.begin(), mask.end(), rng);
            } else {
                const double frac = variant == 0 ? 0.08 : 0.6;
                for (size_t i = 0; i < ct.getNumVoxels(); ++i)
                    if (u(rng) < frac) mask.push_back(i);
            }
            check(ct, dg, mask, variant == 3 ? "shuffled-order mask" : family.c_str());
        }
        // A mask with REPEATED CT indices. Nearest-neighbour is a function, so two *distinct* CT
        // voxels can never claim the same dose voxel and the dedupe is invisible to every other
        // family here — but a structure set that lists one voxel twice (a union of overlapping
        // masks, or a mask rebuilt by appending) is exactly the input that turns a missing dedupe
        // into an inflated V_TV. The reference scans the dose grid and cannot double-count; the
        // fast path must match it.
        {
            std::vector<size_t> dup;
            for (size_t i = 0; i < ct.getNumVoxels(); ++i) {
                dup.push_back(i);
                if (i % 2 == 0) dup.push_back(i);   // every even index twice
            }
            check(ct, dg, dup, (family + " / duplicated indices").c_str());
        }
        // A single-slice slab: the thin-target shape the unreachable-slice case lives on.
        const auto cd = ct.getDimensions();
        if (cd[2] > 0) {
            std::vector<size_t> slab;
            const size_t k = cd[2] / 2;
            for (size_t j = 0; j < cd[1]; ++j)
                for (size_t i = 0; i < cd[0]; ++i) slab.push_back(i + j * cd[0] + k * cd[0] * cd[1]);
            check(ct, dg, slab, (family + " / slab").c_str());
        }
    }

    // The sweep must have exercised the fast path and produced non-empty results; a run where
    // every case fell back to the reference would prove nothing.
    EXPECT_GT(cases, 500);
    EXPECT_GT(fastCases, 100) << "no case reached the fast path — the equivalence is untested";
    EXPECT_GT(nonEmptyCases, 50) << "no case produced a non-empty mask — the equivalence is vacuous";
    EXPECT_GT(fastNonEmptyCases, 50)
        << "no case both took the fast path and produced a non-empty mask — the equivalence is vacuous";
    // The load-bearing one: `fastCases` is a PREDICTION from a re-implemented predicate and can be
    // satisfied by a build in which the fast path does not exist. `observedFastPath` cannot — it
    // counts results that only the fast path could have produced. Delete the fast path (route every
    // call to Grid::resampleMaskNearestToGrid) and the set comparisons all still pass while this
    // drops to 0.
    EXPECT_GT(observedFastPath, 20)
        << "no case was OBSERVED on the fast path (non-ascending emission from a shuffled mask): "
           "either the guard no longer admits these cases or the fast path is not being reached, and "
           "the equivalence above is comparing the reference with itself";
}

// ── Out-of-range CT indices are dropped, not folded into the mask's bounding box ─────────────
//
// `resampleTargetMaskOntoDoseGrid` skips any index at or beyond `ctGrid.getNumVoxels()` twice: once
// while folding the mask's bounding box, and again in the emission loop. Both are load-bearing and
// neither was covered. A structure mask can carry indices from a DIFFERENT grid — a contour
// rasterised against an older CT, or a mask written by a tool that used the dose grid's dimensions —
// and the reference (`Grid::resampleMaskNearestToGrid`) drops them by bounds-checking the rounded
// source index. The fast path must drop them too, or it treats them as real CT voxels.
//
// Removing the guards is not a silent no-op here. CT 4x4x4 has 64 voxels; flat index 64 decomposes
// to (0, 0, 4), and iz = 4 is a slice that does not exist in the CT but DOES exist in a dose grid
// tall enough to reach it. Without the guard the fast path claims that dose slice for a voxel the
// reference refuses to sample, so the mask comes out bigger than the engine's.
TEST(PlanQualityIndices, OutOfRangeCtIndicesAreDroppedNotFoldedIntoTheMask) {
    const Grid ct = makeBox(4, 4, 4, {1.0, 1.0, 1.0});      // 64 voxels
    const Grid dg = makeBox(4, 4, 8, {1.0, 1.0, 1.0});      // reaches CT iz = 4…7

    // Real mask: the two central slices.
    std::vector<size_t> valid;
    for (size_t k = 2; k < 4; ++k)
        for (size_t j = 0; j < 4; ++j)
            for (size_t i = 0; i < 4; ++i) valid.push_back(i + j * 4 + k * 16);
    ASSERT_EQ(valid.size(), 32u);

    // Same mask plus indices that name voxels the CT grid does not have. 64 → (0,0,4); 1000 → way out.
    auto polluted = valid;
    polluted.push_back(64);
    polluted.push_back(1000);
    polluted.push_back(ct.getNumVoxels());

    const auto clean = PlanAnalysis::resampleTargetMaskOntoDoseGrid(ct, dg, valid);
    const auto dirty = PlanAnalysis::resampleTargetMaskOntoDoseGrid(ct, dg, polluted);
    EXPECT_EQ(dirty, clean)
        << "an out-of-range index was folded into the bounding box or emitted as a real CT voxel";
    EXPECT_FALSE(clean.empty()) << "the fixture's valid mask must reach the fast path at all";

    // And it must agree with the reference, which is the contract the whole fast path exists to keep.
    auto asSet = [](std::vector<size_t> v) {
        std::sort(v.begin(), v.end());
        v.erase(std::unique(v.begin(), v.end()), v.end());
        return v;
    };
    EXPECT_EQ(asSet(dirty),
              asSet(Grid::resampleMaskNearestToGrid(ct, dg, polluted)));

    // A mask whose indices are ALL out of range must come back empty rather than widening the
    // bounding-box sentinels: the `loS[0] > hiS[0]` early return is what stops the per-axis table
    // from being sized by `hiS - loS + 1` underflowing to ~2^64. Without it the call does not return
    // a wrong answer, it tries to allocate one and dies — so this half of the guard is the one that
    // turns a bad mask into a crash.
    const std::vector<size_t> allBad = {64, 65, 999999};
    EXPECT_TRUE(PlanAnalysis::resampleTargetMaskOntoDoseGrid(ct, dg, allBad).empty());
    EXPECT_TRUE(Grid::resampleMaskNearestToGrid(ct, dg, allBad).empty());

    // The bounding-box guard is load-bearing for a second reason: the per-axis table is sized
    // `hiS - loS + 1`, so an index that widens `hiS` to ~1e17/16 widens the table to ~1e18 entries.
    // With the guard the index is skipped and the call returns empty; without it the sizing throws
    // (or attempts an exabyte allocation). A bad mask must be a rejected mask, not a dead process.
    std::vector<size_t> huge = valid;
    huge.push_back(static_cast<size_t>(1.5e19));   // iz = 1.5e19/16 ≈ 9.4e17
    std::vector<size_t> out;
    EXPECT_NO_THROW(out = PlanAnalysis::resampleTargetMaskOntoDoseGrid(ct, dg, huge));
    EXPECT_EQ(out, clean) << "a single absurd index changed the resampled mask";
}

// ── A dose BUFFER smaller than its GRID must not leak into the CI denominators ───────────────
//
// `computeStats` compares `dose.size()` against `doseGrid.getNumVoxels()` and, when the buffer is
// short, erases resampled target indices the buffer cannot hold. Dropping them only from the
// isodose counts (which are already limited to the buffer) while leaving V_TV whole would shrink
// every numerator against an unshrunk denominator: R50 = V_50%/V_TV would fall BELOW 1 for a target
// fully inside the 50 % isodose, breaking the inequality this field exists to guarantee.
//
// The fixture builds the disagreement `DoseMatrix::allocate()` cannot produce, by exploiting the
// fact that `std::vector::resize` shrinks size but not capacity:
//   allocate on the big grid (size = capacity = 1000) → allocate on a 10× smaller grid (size 100,
//   capacity still 1000) → set the big grid back. Now grid says 1000, buffer says 100, and the
//   reads the sampling loop makes past index 99 still land inside the allocation, so the test
//   exercises the guard rather than undefined behaviour.
TEST(PlanQualityIndices, TruncatedDoseBufferTruncatesTargetVolumeNotJustTheCounts) {
    const Grid big = makeBox(10, 10, 10, {1.0, 1.0, 1.0});   // 1000 voxels
    const Grid small = makeBox(10, 10, 1, {1.0, 1.0, 1.0});  // 100 voxels

    DoseMatrix dose;
    dose.setGrid(big);
    dose.allocate();
    std::fill(dose.data(), dose.data() + dose.size(), 60.0);
    dose.setGrid(small);
    dose.allocate();                                          // size 100, capacity 1000
    ASSERT_EQ(dose.size(), 100u);
    dose.setGrid(big);                                        // grid 1000, buffer 100
    ASSERT_EQ(dose.getGrid().getNumVoxels(), 1000u);

    auto patient = makePatientWith(big, {{"PTV", "TARGET", allVoxels(1000), false}});
    const auto stats = PlanAnalysis::computeStats(dose, patient, big, 60.0);
    ASSERT_EQ(stats.size(), 1u);
    const auto& s = stats.front();

    // V_TV is truncated to what the buffer can actually support: 100 dose voxels at 0.001 cm³.
    EXPECT_DOUBLE_EQ(s.targetVolumeDoseGridCm3, 0.1);
    // The invariant the erase exists to protect. Without it V_TV is 1.0 cm³ while V_50% stays
    // 0.1 cm³ (the counts are buffer-limited), so R50 reports 0.1 — a target fully inside its own
    // 50 % isodose measured as smaller than the shell that contains it.
    EXPECT_GE(s.r50, 1.0) << "R50 < 1 means V_TV was left whole while the isodose counts were truncated";
    EXPECT_DOUBLE_EQ(s.r50, 1.0);
    EXPECT_LE(s.paddickCI, 1.0);
}

// ── An assumed prescription must be labelled as assumed on every output surface ──────────────
//
// The prescription is the divisor of CI, HI, Paddick CI, R50 and GI. When a plan carries none, the
// reporting path substitutes kDefaultPrescriptionGy — a number the plan never stated. Printed bare,
// "Prescription: 60.00 Gy" is byte-identical to a plan that genuinely prescribes 60 Gy, and the
// fabricated divisor then gets quoted as a plan fact. That is the most likely route to a misquoted
// number in this whole family, so the flag has to reach the printer and the CSV, not just the struct.
TEST(PlanQualityIndices, AssumedPrescriptionIsLabelledAsAssumedEverywhere) {
    const Grid grid = makeBox(1, 1, 4, {1.0, 1.0, 1.0});
    // A body is needed for the aggregate to be VALID at all — and the printer returns early on an
    // invalid one, before ever reaching the prescription line this test is about.
    auto patient = makePatientWith(grid, {
        {"PTV", "TARGET", allVoxels(4), false},
        {"BODY", "EXTERNAL", allVoxels(4), true},
    });
    auto dose = makeDose(grid, std::vector<double>(4, 60.0));
    const auto stats = PlanAnalysis::computeStats(dose, patient, grid,
                                                  PlanQualityIndices::kDefaultPrescriptionGy);
    ASSERT_EQ(stats.size(), 2u);

    // The flag is a caller assertion, not something the value can reveal: 60 Gy is both the fallback
    // AND a prescription real plans carry. Both calls below use the identical number.
    const auto assumed = PlanAnalysis::computePlanQualityIndices(
        stats, PlanQualityIndices::kDefaultPrescriptionGy, true);
    const auto stated = PlanAnalysis::computePlanQualityIndices(
        stats, PlanQualityIndices::kDefaultPrescriptionGy, false);
    ASSERT_TRUE(assumed.valid) << assumed.note;
    ASSERT_TRUE(stated.valid) << stated.note;
    EXPECT_TRUE(assumed.prescriptionIsFallback);
    EXPECT_FALSE(stated.prescriptionIsFallback);
    EXPECT_DOUBLE_EQ(assumed.prescribedDoseGy, stated.prescribedDoseGy)
        << "the two differ only in provenance, never in the numbers";

    std::ostringstream a, b;
    PlanAnalysis::printPlanQualityIndices(assumed, a);
    PlanAnalysis::printPlanQualityIndices(stated, b);

    // Matched on the Prescription LINE rather than an exact byte sequence, so the assertion does not
    // break when the column padding or the dash changes; what must not change is that the assumed
    // one says so and the stated one does not.
    auto rxLine = [](const std::string& text) {
        const auto pos = text.find("Prescription:");
        if (pos == std::string::npos) return std::string();
        return text.substr(pos, text.find('\n', pos) - pos);
    };
    const auto la = rxLine(a.str()), lb = rxLine(b.str());
    EXPECT_NE(la.find("60.00 Gy"), std::string::npos) << la;
    EXPECT_NE(la.find("assumed"), std::string::npos) << la;
    EXPECT_NE(la.find("plan carries no prescription"), std::string::npos) << la;
    EXPECT_EQ(lb.find("assumed"), std::string::npos)
        << "a plan that states 60 Gy must not be labelled as assuming it: " << lb;

}
