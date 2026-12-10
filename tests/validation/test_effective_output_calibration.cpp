#include <gtest/gtest.h>
#include "validation/EffectiveOutputCalibration.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace optirad::tests {

namespace {

// Uniform cube of the given value on a spacing-mm grid of n^3 voxels at the default origin.
DoseMatrix makeCube(size_t n, double spacing, double value) {
    Grid g;
    g.setDimensions(n, n, n);
    g.setSpacing(spacing, spacing, spacing);
    g.setOrigin(Vec3{0, 0, 0});
    DoseMatrix d;
    d.setGrid(g);
    d.allocate();
    for (size_t k = 0; k < n; ++k)
        for (size_t j = 0; j < n; ++j)
            for (size_t i = 0; i < n; ++i) d.at(i, j, k) = value;
    return d;
}

// Gaussian blob centred at the middle of an n^3 grid (origin-shifted); peak 100 * scale. The default
// sigma of 30 mm keeps the inter-voxel gradient below the 5%-of-max exclusion inside the >= 50%
// region, so the whole high-dose volume participates in the fit.
DoseMatrix makeBlob(size_t n, double spacing, double scale, double sigma = 30.0,
                    Vec3 origin = Vec3{0, 0, 0}) {
    Grid g;
    g.setDimensions(n, n, n);
    g.setSpacing(spacing, spacing, spacing);
    g.setOrigin(origin);
    DoseMatrix d;
    d.setGrid(g);
    d.allocate();
    const double c = origin[0] + 0.5 * (n - 1) * spacing;
    const double cy = origin[1] + 0.5 * (n - 1) * spacing;
    const double cz = origin[2] + 0.5 * (n - 1) * spacing;
    for (size_t k = 0; k < n; ++k)
        for (size_t j = 0; j < n; ++j)
            for (size_t i = 0; i < n; ++i) {
                const double x = origin[0] + i * spacing - c;
                const double y = origin[1] + j * spacing - cy;
                const double z = origin[2] + k * spacing - cz;
                d.at(i, j, k) = scale * 100.0 * std::exp(-(x * x + y * y + z * z) / (2 * sigma * sigma));
            }
    return d;
}

DicomContext validContext() {
    DicomContext c;
    c.frameOfReferenceUID = "1.2.840.1.FOE";
    c.rtDoseSOPInstanceUID = "1.2.840.1.DOSE";
    c.rtDoseFrameOfReferenceUID = "1.2.840.1.FOE";
    c.rtDoseReferencedRTPlanUID = "1.2.840.1.PLAN";
    c.rtDoseDoseType = "PHYSICAL";
    c.rtDoseDoseUnits = "GY";
    c.rtDoseDoseSummationType = "PLAN";
    c.rtDoseHasDoseGridScaling = true;
    c.rtDoseDoseGridScaling = 0.01;
    return c;
}

ImportedPlan validPlan() {
    ImportedPlan p;
    p.sopInstanceUID = "1.2.840.1.PLAN";
    return p;
}

} // namespace

TEST(EffectiveOutputCalibration, ExactFactorOnUniformlyScaledIdenticalShapes) {
    auto ours = makeBlob(21, 2.0, 1.0);
    auto vendor = makeBlob(21, 2.0, 0.876);  // an arbitrary factor of the Burdenko-001 magnitude
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    ASSERT_TRUE(est.ok) << est.problem;
    EXPECT_NEAR(est.factor, 0.876, 1e-12);
    EXPECT_FALSE(est.poorFit);
    EXPECT_LT(est.mad, 1e-12);
    EXPECT_LT(est.iqr, 1e-12);
    EXPECT_GT(est.nVoxels, 16u);
    EXPECT_LE(est.nVoxels, est.nHighDose);
}

TEST(EffectiveOutputCalibration, RecoversFactorOnUniformPlateau) {
    auto ours = makeCube(12, 2.0, 60.0);
    auto vendor = makeCube(12, 2.0, 54.0);  // ratio 0.9 everywhere
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    ASSERT_TRUE(est.ok) << est.problem;
    EXPECT_NEAR(est.factor, 0.9, 1e-12);
}

TEST(EffectiveOutputCalibration, SharpStepDoesNotBiasTheFit) {
    // Plateau ratio 0.9, plus a one-voxel hot spike whose ratio is ~1.85. The spike and its six face
    // neighbours are steep-gradient voxels and must be excluded from the sample.
    auto ours = makeCube(12, 2.0, 60.0);
    auto vendor = makeCube(12, 2.0, 54.0);
    vendor.at(6, 6, 6) = 100.0;  // vendor max: the cut and the gradient tolerance scale with it
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    ASSERT_TRUE(est.ok) << est.problem;
    EXPECT_NEAR(est.factor, 0.9, 1e-12);
    EXPECT_LT(est.mad, 1e-12);
    // The count pins the exclusion itself: a single spike cannot move a 1728-voxel median, so only
    // the exact survivor count proves the gradient block ran (spike + 6 neighbours removed).
    EXPECT_EQ(est.nHighDose, 1728u);
    EXPECT_EQ(est.nVoxels, 1728u - 7u);
}

TEST(EffectiveOutputCalibration, MedianNotMeanUnderInlierOutlierMix) {
    // A 9x9x9 block at ratio 1.5 (in range, so the ratio filter keeps it) inside a ratio-0.9 plateau.
    // The block's interior survives the gradient exclusion: 343 outliers among 856 survivors (513
    // inliers > half), so the median is exactly 0.9 while the mean would be ~1.14, and p75 = 1.5
    // proves the outliers are sample members rather than filtered away.
    auto ours = makeCube(12, 2.0, 60.0);
    auto vendor = makeCube(12, 2.0, 54.0);
    for (size_t k = 1; k < 10; ++k)
        for (size_t j = 1; j < 10; ++j)
            for (size_t i = 1; i < 10; ++i) vendor.at(i, j, k) = 90.0;
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    ASSERT_TRUE(est.ok) << est.problem;
    EXPECT_NEAR(est.factor, 0.9, 1e-12);
    EXPECT_GT(est.p75, 0.9);
    EXPECT_EQ(est.nVoxels, 856u);  // 1728 high-dose minus the steep-gradient shell of the block
    EXPECT_TRUE(est.poorFit);      // the IQR arm of the quality gate
}

TEST(EffectiveOutputCalibration, NoExtrapolationOutsideTheEvaluatedGrid) {
    // The vendor cube extends far beyond ours; the outside region has a different (in-range) ratio.
    // Without the bounds check, interpolateAt's CLAMPING would silently feed the edge value (60) to
    // those voxels - their neighbours are identical, so the gradient exclusion cannot catch them -
    // and ~12000 clamped voxels at ratio 1.8 would swamp the ~1728 overlap voxels: the median would
    // jump to 1.8. With it, the fit is exactly the overlap ratio 0.9.
    auto ours = makeCube(12, 2.0, 60.0);
    auto vendor = makeCube(24, 2.0, 108.0);
    for (size_t k = 0; k < 12; ++k)
        for (size_t j = 0; j < 12; ++j)
            for (size_t i = 0; i < 12; ++i) vendor.at(i, j, k) = 54.0;
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    ASSERT_TRUE(est.ok) << est.problem;
    EXPECT_NEAR(est.factor, 0.9, 1e-12);
    EXPECT_LE(est.nVoxels, 12u * 12 * 12);  // never more than the overlap
}

TEST(EffectiveOutputCalibration, FlagsPoorFitQuality) {
    // Two plateaus at ratios 0.8 and 1.0: the median (0.9) describes neither and applying it would
    // degrade one half. MAD/factor = 0.1/0.9 >> 2.5% must raise the poorFit flag.
    auto ours = makeCube(12, 2.0, 60.0);
    auto vendor = makeCube(12, 2.0, 60.0);
    for (size_t k = 0; k < 6; ++k)
        for (size_t j = 0; j < 12; ++j)
            for (size_t i = 0; i < 12; ++i) vendor.at(i, j, k) = 48.0;
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    ASSERT_TRUE(est.ok) << est.problem;
    EXPECT_NEAR(est.factor, 0.9, 0.05);
    EXPECT_TRUE(est.poorFit);
    EXPECT_GT(est.mad, 0.025 * est.factor);

    // The same fixture with the thresholds widened is no longer poor: poorFit is the gate's verdict,
    // not a property of the numbers alone.
    EffectiveOutputCalibration::Options loose;
    loose.maxMadFraction = 0.5;
    loose.maxIqrFraction = 1.0;
    EXPECT_FALSE(EffectiveOutputCalibration::estimate(vendor, ours, loose).poorFit);
}

TEST(EffectiveOutputCalibration, LowDoseVoxelsAreExcluded) {
    // The shell has ratio 1.0 but sits below 50% of the vendor max; only the core (ratio 0.9) counts.
    auto ours = makeCube(12, 2.0, 0.0);
    auto vendor = makeCube(12, 2.0, 0.0);
    for (size_t k = 0; k < 12; ++k)
        for (size_t j = 0; j < 12; ++j)
            for (size_t i = 0; i < 12; ++i) {
                const bool core = i >= 3 && i < 9 && j >= 3 && j < 9 && k >= 3 && k < 9;
                ours.at(i, j, k) = core ? 60.0 : 10.0;
                vendor.at(i, j, k) = core ? 54.0 : 10.0;
            }
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    ASSERT_TRUE(est.ok) << est.problem;
    EXPECT_NEAR(est.factor, 0.9, 1e-12);
    EXPECT_LT(est.nVoxels, est.nHighDose + 1);  // nothing above the cut was outside the core
}

TEST(EffectiveOutputCalibration, RefusesWhenTooFewVoxelsSurvive) {
    auto ours = makeCube(2, 2.0, 60.0);
    auto vendor = makeCube(2, 2.0, 54.0);  // 8 voxels < the minimum of 16
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    EXPECT_FALSE(est.ok);
    EXPECT_NE(est.problem.find("comparable voxels"), std::string::npos) << est.problem;
}

TEST(EffectiveOutputCalibration, RefusesRatiosOutsideThePlausibleRange) {
    auto ours = makeCube(12, 2.0, 60.0);
    auto vendor = makeCube(12, 2.0, 180.0);  // ratio 3.0: a unit error, not a calibration
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    EXPECT_FALSE(est.ok);
}

TEST(EffectiveOutputCalibration, HandlesDifferentGridsInPatientSpace) {
    // Same physical blob on the same 4 mm grid geometry with the vendor origin shifted 1 mm in x:
    // exercises the patient-space mapping (fractional target coordinates) between two dose grids.
    auto ours = makeBlob(21, 4.0, 1.0 / 0.876, 30.0);
    auto vendor = makeBlob(21, 4.0, 1.0, 30.0, Vec3{1.0, 0.0, 0.0});
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    ASSERT_TRUE(est.ok) << est.problem;
    EXPECT_NEAR(est.factor, 0.876, 0.02);  // trilinear sampling of the shifted grid limits the exactness
}

TEST(EffectiveOutputCalibration, RefusesEmptyVolumes) {
    DoseMatrix empty;
    auto cube = makeCube(4, 2.0, 10.0);
    EXPECT_THROW(EffectiveOutputCalibration::estimate(empty, cube), std::invalid_argument);
    EXPECT_THROW(EffectiveOutputCalibration::estimate(cube, empty), std::invalid_argument);
}

TEST(EffectiveOutputCalibration, ZeroVendorIsRefusedNotCrashed) {
    auto ours = makeCube(12, 2.0, 60.0);
    auto vendor = makeCube(12, 2.0, 0.0);
    const auto est = EffectiveOutputCalibration::estimate(vendor, ours);
    EXPECT_FALSE(est.ok);
}

TEST(EffectiveOutputCalibrationGate, UsableWhenEverythingMatches) {
    const auto g = EffectiveOutputCalibration::checkVendorRtDose(validContext(), validPlan());
    EXPECT_TRUE(g.usable) << g.reason;
    EXPECT_TRUE(g.reason.empty());
}

TEST(EffectiveOutputCalibrationGate, RefusesWithoutAnImportedRtDose) {
    DicomContext c;
    const auto g = EffectiveOutputCalibration::checkVendorRtDose(c, validPlan());
    EXPECT_FALSE(g.usable);
    EXPECT_NE(g.reason.find("no RTDOSE"), std::string::npos) << g.reason;
}

TEST(EffectiveOutputCalibrationGate, RefusesPlanUidMismatchWithBothUidsShown) {
    auto c = validContext();
    c.rtDoseReferencedRTPlanUID = "1.2.840.999.OTHER";  // the JOHN_DOE_LUNG case
    const auto g = EffectiveOutputCalibration::checkVendorRtDose(c, validPlan());
    EXPECT_FALSE(g.usable);
    EXPECT_NE(g.reason.find("1.2.840.999.OTHER"), std::string::npos) << g.reason;
    EXPECT_NE(g.reason.find("1.2.840.1.PLAN"), std::string::npos) << g.reason;
}

TEST(EffectiveOutputCalibrationGate, RefusesMissingReferencedPlanSequence) {
    auto c = validContext();
    c.rtDoseReferencedRTPlanUID.clear();
    EXPECT_FALSE(EffectiveOutputCalibration::checkVendorRtDose(c, validPlan()).usable);
}

TEST(EffectiveOutputCalibrationGate, RefusesNonPhysicalDoseType) {
    auto c = validContext();
    c.rtDoseDoseType = "REFLECTED";
    const auto g = EffectiveOutputCalibration::checkVendorRtDose(c, validPlan());
    EXPECT_FALSE(g.usable);
    EXPECT_NE(g.reason.find("REFLECTED"), std::string::npos) << g.reason;
}

TEST(EffectiveOutputCalibrationGate, RefusesNonGyDoseUnits) {
    auto c = validContext();
    c.rtDoseDoseUnits = "CGY";
    const auto g = EffectiveOutputCalibration::checkVendorRtDose(c, validPlan());
    EXPECT_FALSE(g.usable);
    EXPECT_NE(g.reason.find("CGY"), std::string::npos) << g.reason;
    c.rtDoseDoseUnits.clear();  // absent is not GY either: the pixels cannot be trusted as Gy
    EXPECT_FALSE(EffectiveOutputCalibration::checkVendorRtDose(c, validPlan()).usable);
}

TEST(EffectiveOutputCalibrationGate, RefusesNonPlanSummation) {
    auto c = validContext();
    c.rtDoseDoseSummationType = "BEAM";
    const auto g = EffectiveOutputCalibration::checkVendorRtDose(c, validPlan());
    EXPECT_FALSE(g.usable);
    EXPECT_NE(g.reason.find("BEAM"), std::string::npos) << g.reason;
}

TEST(EffectiveOutputCalibrationGate, RefusesMissingOrBrokenDoseGridScaling) {
    auto c = validContext();
    c.rtDoseHasDoseGridScaling = false;
    EXPECT_FALSE(EffectiveOutputCalibration::checkVendorRtDose(c, validPlan()).usable);
    c = validContext();
    c.rtDoseDoseGridScaling = 0.0;
    EXPECT_FALSE(EffectiveOutputCalibration::checkVendorRtDose(c, validPlan()).usable);
    c = validContext();
    c.rtDoseDoseGridScaling = std::numeric_limits<double>::quiet_NaN();
    EXPECT_FALSE(EffectiveOutputCalibration::checkVendorRtDose(c, validPlan()).usable);
}

TEST(EffectiveOutputCalibrationGate, RefusesFrameOfReferenceMismatch) {
    auto c = validContext();
    c.rtDoseFrameOfReferenceUID = "1.2.840.1.OTHERFOE";
    EXPECT_FALSE(EffectiveOutputCalibration::checkVendorRtDose(c, validPlan()).usable);
    // An unknown FoR on either side is not a mismatch (many RTDOSEs omit it).
    c = validContext();
    c.rtDoseFrameOfReferenceUID.clear();
    EXPECT_TRUE(EffectiveOutputCalibration::checkVendorRtDose(c, validPlan()).usable);
}

// ---- Prescription-sanity arm (Burdenko-029 class: internally consistent partial grids) ----

TEST(EffectiveOutputCalibrationPrescriptionSanity, RefusesPartialGridFarBelowPrescription) {
    // The 029 cohort case: a 10 Gy cube against a 60 Gy prescription (0.17x) is a partial/boost
    // grid; MAD/IQR cannot see it because the grid is uniformly scaled over its own region.
    auto plan = validPlan();
    plan.prescribedDose = 60.0;
    const auto g = EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 10.0), plan);
    EXPECT_FALSE(g.usable);
    EXPECT_NE(g.reason.find("10.00 Gy"), std::string::npos) << g.reason;
    EXPECT_NE(g.reason.find("60.00 Gy"), std::string::npos) << g.reason;
}

TEST(EffectiveOutputCalibrationPrescriptionSanity, AcceptsFullCourseGridAtOrAbovePrescription) {
    // Clean cohort patients: RTDOSE max 62.4-69.1 Gy against 60-66 Gy prescriptions.
    auto plan = validPlan();
    plan.prescribedDose = 60.0;
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 65.0), plan).usable);
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 60.0), plan).usable);
    // Just under the 0.9 threshold is refused; just over is accepted.
    EXPECT_FALSE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 53.9), plan).usable);
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 54.1), plan).usable);
}

TEST(EffectiveOutputCalibrationPrescriptionSanity, AcceptsBoostGridAbovePrescription) {
    // The check is one-sided: multi-course/boost plans legitimately exceed the prescription.
    auto plan = validPlan();
    plan.prescribedDose = 60.0;
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 80.0), plan).usable);
}

TEST(EffectiveOutputCalibrationPrescriptionSanity, SkippedWhenPrescriptionUnavailable) {
    // No RTPLAN prescription (absent or zero): no reference level exists, so the arm passes.
    auto plan = validPlan();
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 10.0), plan).usable);
    plan.prescribedDose = 0.0;
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 10.0), plan).usable);
    // A non-finite prescription is treated the same way: no usable reference, arm skipped.
    plan.prescribedDose = std::numeric_limits<double>::quiet_NaN();
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 10.0), plan).usable);
    plan.prescribedDose = std::numeric_limits<double>::infinity();
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 10.0), plan).usable);
    // With a prescription, an all-zero/empty vendor grid still cannot be a plan dose.
    plan.prescribedDose = 60.0;
    EXPECT_FALSE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 0.0), plan).usable);
    // Nor can a grid whose maximum is NaN (a corrupt voxel): refused, not skipped.
    EXPECT_FALSE(EffectiveOutputCalibration::checkPrescriptionSanity(
        makeCube(6, 2.0, std::numeric_limits<double>::quiet_NaN()), plan).usable);
}

// The comparison is a strict "<", so a grid sitting exactly on the 0.9x floor is accepted.
TEST(EffectiveOutputCalibrationPrescriptionSanity, ExactThresholdBoundaryIsAccepted) {
    auto plan = validPlan();
    plan.prescribedDose = 60.0;
    // 0.9 * 60.0 == 54.0 is exact in binary floating point, so this pins the strict inequality.
    ASSERT_EQ(0.9 * 60.0, 54.0);
    EXPECT_TRUE(EffectiveOutputCalibration::checkPrescriptionSanity(makeCube(6, 2.0, 54.0), plan).usable);
}

TEST(EffectiveOutputCalibration, DescribeSelectionMentionsTheRules) {
    const std::string s = EffectiveOutputCalibration::describeSelection({});
    EXPECT_NE(s.find("median"), std::string::npos) << s;
    EXPECT_NE(s.find("50.0%"), std::string::npos) << s;
    EXPECT_NE(s.find("5.0%"), std::string::npos) << s;
}

} // namespace optirad::tests
