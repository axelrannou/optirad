#include <gtest/gtest.h>
#include "io/DicomExporter.hpp"
#include "io/DicomImporter.hpp"
#include "core/Plan.hpp"
#include "core/workflow/ImportedPlanConverter.hpp"
#include "../ScopedTempDir.hpp"

#include <dcmtk/dcmdata/dctk.h>
#include <cmath>
#include <filesystem>

namespace optirad::tests {

namespace {

/// Two-arc synthetic delivery: arc 1 CW 45->135 (collimator 15), arc 2 CC
/// 225->135 (couch -10), 4-degree slices, 5 leaf pairs over [-20, 20] mm.
struct SyntheticArc {
    VmatSettings settings;
    ArcSequenceResult sequence;
};

SyntheticArc makeSyntheticSequence() {
    SyntheticArc s;
    // 3-degree control points on 90-degree arcs: 30 slices per arc, and the
    // sector spacing is the derived one (3 x round(10/3) = 9) so the settings
    // re-derived from the export must match these exactly.
    s.settings.controlPointSpacingDeg = 3.0;
    s.settings.optimizationSpacingDeg = VmatSettings::deriveOptimizationSpacingDeg(3.0);
    ArcSpec arc0;
    arc0.startAngle = 45.0; arc0.stopAngle = 135.0; arc0.clockwise = true;
    arc0.couchAngle = 0.0; arc0.collimatorAngle = 15.0;
    ArcSpec arc1;
    arc1.startAngle = 225.0; arc1.stopAngle = 135.0; arc1.clockwise = false;
    arc1.couchAngle = -10.0; arc1.collimatorAngle = 0.0;
    s.settings.arcs = {arc0, arc1};

    const std::vector<double> boundaries = {-20.0, -12.0, -4.0, 4.0, 12.0, 20.0};
    const auto cps = ArcGeometry::controlPoints(s.settings);
    double total = 0.0;
    for (const auto& g : cps) {
        DeliveredControlPoint dcp;
        dcp.geometry = g;
        dcp.aperture.bankA.resize(5);
        dcp.aperture.bankB.resize(5);
        for (size_t i = 0; i < 5; ++i) {
            dcp.aperture.bankA[i] = -14.0 + 2.5 * static_cast<double>(i) + 0.05 * g.offset;
            dcp.aperture.bankB[i] = 14.0 - 1.5 * static_cast<double>(i) - 0.05 * g.width;
        }
        dcp.aperture.weight = 2.0 + 0.1 * static_cast<double>(g.offset);
        dcp.mu = dcp.aperture.weight;
        dcp.leafPairBoundariesZ = boundaries;
        total += dcp.mu;
        s.sequence.controlPoints.push_back(std::move(dcp));
    }
    s.sequence.totalMU = total;
    return s;
}

Plan vmatPlan(const VmatSettings& settings) {
    Plan plan;
    Machine machine;
    MachineMeta meta;
    meta.name = "Test";
    meta.SAD = 1000.0;
    machine.setMeta(meta);
    plan.setMachine(machine);
    plan.setNumOfFractions(30);
    plan.setDeliveryMode(DeliveryMode::VMAT);
    plan.setVmatSettings(settings);
    plan.setPrescribedDose(60.0);
    StfProperties props;
    props.isoCenters = {{1.5, -2.5, 3.5}};
    plan.setStfProperties(props);
    return plan;
}

} // namespace

TEST(VmatExportTest, ArcPlanRoundTripsThroughTheImporter) {
    const SyntheticArc synth = makeSyntheticSequence();
    const Plan plan = vmatPlan(synth.settings);

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_vmat_roundtrip";
    // Registered before the first ASSERT_* so the fixture is removed on every exit path.
    const ScopedTempDir cleanup{dir};
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportVmatPlan(plan, synth.sequence, DicomContext{}, dir.string(), &uid));

    DicomImporter importer;
    const auto imported = importer.importRTPlan((dir / ("RP." + uid + ".dcm")).string());
    ASSERT_NE(imported, nullptr);
    EXPECT_EQ(imported->numFractions, 30);
    EXPECT_NEAR(imported->prescribedDose, 60.0, 1e-3);
    ASSERT_EQ(imported->beams.size(), 2u);
    for (const auto& b : imported->beams) {
        EXPECT_TRUE(b.isArc);
        EXPECT_FALSE(b.fff);
        EXPECT_EQ(b.leafBoundaries.size(), 6u);
    }

    // Arc geometry survives the round trip.
    const VmatSettings back = ImportedPlanConverter::toVmatSettings(*imported);
    ASSERT_EQ(back.arcs.size(), 2u);
    // Spacing settings survive too: the paired-boundary layout parks the
    // gantry on half the control points, and toVmatSettings must not count
    // those zero-travel gaps (each import->resequence->export cycle would
    // otherwise halve the spacing and double the control point count).
    EXPECT_NEAR(back.controlPointSpacingDeg, synth.settings.controlPointSpacingDeg, 1e-6);
    EXPECT_NEAR(back.optimizationSpacingDeg, synth.settings.optimizationSpacingDeg, 1e-6);
    for (size_t a = 0; a < 2; ++a) {
        const ArcSpec& w = synth.settings.arcs[a];
        const ArcSpec& g = back.arcs[a];
        EXPECT_NEAR(g.startAngle, w.startAngle, 1e-4) << "arc " << a;
        EXPECT_NEAR(g.stopAngle, w.stopAngle, 1e-4) << "arc " << a;
        EXPECT_EQ(g.clockwise, w.clockwise) << "arc " << a;
        EXPECT_NEAR(g.span(), w.span(), 1e-4) << "arc " << a;
        EXPECT_NEAR(g.collimatorAngle, w.collimatorAngle, 1e-4) << "arc " << a;
        EXPECT_NEAR(g.couchAngle, w.couchAngle, 1e-4) << "arc " << a;
    }

    // The plan matches its own export: no mismatches reported.
    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(*imported, plan).empty());

    // Reconstruct the delivered sequence and compare slice by slice.
    const ArcSequenceResult rt = ImportedPlanConverter::toArcSequence(*imported, plan);
    ASSERT_EQ(rt.controlPoints.size(), synth.sequence.controlPoints.size());
    EXPECT_NEAR(rt.totalMU, synth.sequence.totalMU, 1e-3);

    double maxLeafDev = 0.0, maxMuDev = 0.0, maxAngleDev = 0.0;
    for (size_t k = 0; k < rt.controlPoints.size(); ++k) {
        const auto& want = synth.sequence.controlPoints[k];
        const auto& got = rt.controlPoints[k];
        EXPECT_EQ(got.geometry.arcIndex, want.geometry.arcIndex) << "slice " << k;
        maxAngleDev = std::max(maxAngleDev, std::abs(got.geometry.gantryAngle - want.geometry.gantryAngle));
        maxMuDev = std::max(maxMuDev, std::abs(got.mu - want.mu));
        ASSERT_EQ(got.aperture.bankA.size(), want.aperture.bankA.size()) << "slice " << k;
        for (size_t i = 0; i < want.aperture.bankA.size(); ++i) {
            maxLeafDev = std::max(maxLeafDev, std::abs(got.aperture.bankA[i] - want.aperture.bankA[i]));
            maxLeafDev = std::max(maxLeafDev, std::abs(got.aperture.bankB[i] - want.aperture.bankB[i]));
        }
    }
    // Gantry and MU are exact up to DS rounding; leaves are written at 0.01 mm.
    EXPECT_LT(maxAngleDev, 1e-3);
    EXPECT_LT(maxMuDev, 1e-3);
    EXPECT_LT(maxLeafDev, 0.006);
}

TEST(VmatExportTest, WrittenAttributesFollowTheConventions) {
    const SyntheticArc synth = makeSyntheticSequence();
    const Plan plan = vmatPlan(synth.settings);

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_vmat_attrs";
    const ScopedTempDir cleanup{dir};
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportVmatPlan(plan, synth.sequence, DicomContext{}, dir.string(), &uid));

    DcmFileFormat format;
    ASSERT_TRUE(format.loadFile((dir / ("RP." + uid + ".dcm")).string().c_str()).good());
    DcmDataset* ds = format.getDataset();

    // Tolerance table, patient setup and dose reference are present.
    DcmItem* tol = nullptr;
    ASSERT_TRUE(ds->findAndGetSequenceItem(DCM_ToleranceTableSequence, tol, 0).good());
    DcmItem* setup = nullptr;
    ASSERT_TRUE(ds->findAndGetSequenceItem(DCM_PatientSetupSequence, setup, 0).good());
    DcmItem* doseRef = nullptr;
    ASSERT_TRUE(ds->findAndGetSequenceItem(DCM_DoseReferenceSequence, doseRef, 0).good());
    OFString rx;
    ASSERT_TRUE(doseRef->findAndGetOFString(DCM_TargetPrescriptionDose, rx).good());
    EXPECT_NEAR(std::stod(rx.c_str()), 60.0, 1e-3);

    // Fraction group: BeamMeterset is machine MU per fraction per arc.
    double arc0MU = 0.0, arc1MU = 0.0;
    for (const auto& cp : synth.sequence.controlPoints)
        (cp.geometry.arcIndex == 0 ? arc0MU : arc1MU) += cp.mu;
    DcmItem* fg = nullptr;
    DcmItem* refBeam = nullptr;
    ASSERT_TRUE(ds->findAndGetSequenceItem(DCM_FractionGroupSequence, fg, 0).good());
    ASSERT_TRUE(fg->findAndGetSequenceItem(DCM_ReferencedBeamSequence, refBeam, 0).good());
    OFString meterset;
    ASSERT_TRUE(refBeam->findAndGetOFString(DCM_BeamMeterset, meterset).good());
    EXPECT_NEAR(std::stod(meterset.c_str()), arc0MU * plan.machineMuPerWeight(), 1e-2);

    // Each beam: DYNAMIC, normalized final weight, CP count, first/last weights.
    for (int a = 0; a < 2; ++a) {
        DcmItem* beamItem = nullptr;
        ASSERT_TRUE(ds->findAndGetSequenceItem(DCM_BeamSequence, beamItem, a).good());
        OFString beamType, finalWeight, numCP;
        ASSERT_TRUE(beamItem->findAndGetOFString(DCM_BeamType, beamType).good());
        ASSERT_TRUE(beamItem->findAndGetOFString(DCM_FinalCumulativeMetersetWeight, finalWeight).good());
        ASSERT_TRUE(beamItem->findAndGetOFString(DCM_NumberOfControlPoints, numCP).good());
        EXPECT_EQ(std::string(beamType.c_str()), "DYNAMIC");
        EXPECT_NEAR(std::stod(finalWeight.c_str()), 1.0, 1e-9);

        size_t slices = 0;
        for (const auto& cp : synth.sequence.controlPoints)
            if (static_cast<int>(cp.geometry.arcIndex) == a) ++slices;
        EXPECT_EQ(std::stoi(numCP.c_str()), 2 * static_cast<int>(slices));

        DcmItem* cp0 = nullptr;
        DcmItem* cpLast = nullptr;
        ASSERT_TRUE(beamItem->findAndGetSequenceItem(DCM_ControlPointSequence, cp0, 0).good());
        ASSERT_TRUE(beamItem->findAndGetSequenceItem(DCM_ControlPointSequence, cpLast, -1).good());
        OFString w0, wLast, dir;
        ASSERT_TRUE(cp0->findAndGetOFString(DCM_CumulativeMetersetWeight, w0).good());
        ASSERT_TRUE(cpLast->findAndGetOFString(DCM_CumulativeMetersetWeight, wLast).good());
        ASSERT_TRUE(cp0->findAndGetOFString(DCM_GantryRotationDirection, dir).good());
        EXPECT_NEAR(std::stod(w0.c_str()), 0.0, 1e-9);
        EXPECT_NEAR(std::stod(wLast.c_str()), 1.0, 1e-6);
        EXPECT_EQ(std::string(dir.c_str()), a == 0 ? "CW" : "CC");

        // The meterset convention: last CP weight x BeamMeterset = arc MU.
        DcmItem* refBeamA = nullptr;
        ASSERT_TRUE(fg->findAndGetSequenceItem(DCM_ReferencedBeamSequence, refBeamA, a).good());
        OFString muStr;
        ASSERT_TRUE(refBeamA->findAndGetOFString(DCM_BeamMeterset, muStr).good());
        const double arcMU = a == 0 ? arc0MU : arc1MU;
        EXPECT_NEAR(std::stod(muStr.c_str()), arcMU * plan.machineMuPerWeight(), 1e-2);
    }
}

// The optional Eclipse-style centre-angle layout (N + 2 CPs) round-trips
// through the importer's Voronoi sampler: every slice keeps its exact centre
// angle, width, aperture and MU.
TEST(VmatExportTest, CentreAngleLayoutRoundTripsThroughVoronoiSampler) {
    const SyntheticArc synth = makeSyntheticSequence();
    const Plan plan = vmatPlan(synth.settings);

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_vmat_centre";
    const ScopedTempDir cleanup{dir};
    DicomContext ctx;
    ctx.vmatCentreAngleLayout = true;
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportVmatPlan(plan, synth.sequence, ctx, dir.string(), &uid));

    DicomImporter importer;
    const auto imported = importer.importRTPlan((dir / ("RP." + uid + ".dcm")).string());
    ASSERT_NE(imported, nullptr);
    ASSERT_EQ(imported->beams.size(), 2u);
    // N + 2 control points per arc (one per slice plus the arc ends).
    for (size_t a = 0; a < 2; ++a) {
        size_t slices = 0;
        for (const auto& cp : synth.sequence.controlPoints)
            if (cp.geometry.arcIndex == a) ++slices;
        EXPECT_EQ(imported->beams[a].controlPoints.size(), slices + 2);
    }

    // Spacing and arc geometry survive: the centre-angle layout has uniform
    // steps between slice centres, so the total travel divided by the number of
    // non-degenerate reconstructed slices is the spacing.
    const VmatSettings back = ImportedPlanConverter::toVmatSettings(*imported);
    ASSERT_EQ(back.arcs.size(), 2u);
    EXPECT_NEAR(back.controlPointSpacingDeg, synth.settings.controlPointSpacingDeg, 1e-6);
    EXPECT_NEAR(back.optimizationSpacingDeg, synth.settings.optimizationSpacingDeg, 1e-6);

    EXPECT_TRUE(ImportedPlanConverter::arcPlanMismatches(*imported, plan).empty());

    const ArcSequenceResult rt = ImportedPlanConverter::toArcSequence(*imported, plan);
    ASSERT_EQ(rt.controlPoints.size(), synth.sequence.controlPoints.size());
    EXPECT_NEAR(rt.totalMU, synth.sequence.totalMU, 1e-3);
    double maxLeafDev = 0.0, maxMuDev = 0.0, maxAngleDev = 0.0, maxWidthDev = 0.0;
    for (size_t k = 0; k < rt.controlPoints.size(); ++k) {
        const auto& want = synth.sequence.controlPoints[k];
        const auto& got = rt.controlPoints[k];
        EXPECT_EQ(got.geometry.arcIndex, want.geometry.arcIndex) << "slice " << k;
        maxAngleDev = std::max(maxAngleDev, std::abs(got.geometry.gantryAngle - want.geometry.gantryAngle));
        maxWidthDev = std::max(maxWidthDev, std::abs(got.geometry.width - want.geometry.width));
        maxMuDev = std::max(maxMuDev, std::abs(got.mu - want.mu));
        ASSERT_EQ(got.aperture.bankA.size(), want.aperture.bankA.size()) << "slice " << k;
        for (size_t i = 0; i < want.aperture.bankA.size(); ++i) {
            maxLeafDev = std::max(maxLeafDev, std::abs(got.aperture.bankA[i] - want.aperture.bankA[i]));
            maxLeafDev = std::max(maxLeafDev, std::abs(got.aperture.bankB[i] - want.aperture.bankB[i]));
        }
    }
    EXPECT_LT(maxAngleDev, 1e-3);
    EXPECT_LT(maxWidthDev, 1e-3);
    EXPECT_LT(maxMuDev, 1e-3);
    EXPECT_LT(maxLeafDev, 0.006);
}

// The VMAT export carries the context's patient position instead of asserting HFS.
TEST(VmatExportTest, CarriesContextPatientPosition) {
    const SyntheticArc synth = makeSyntheticSequence();
    const Plan plan = vmatPlan(synth.settings);
    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_vmat_position";
    const ScopedTempDir cleanup{dir};

    DicomContext ctx;
    ctx.patientPosition = "HFP";
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportVmatPlan(plan, synth.sequence, ctx, dir.string(), &uid));
    DcmFileFormat format;
    ASSERT_TRUE(format.loadFile((dir / ("RP." + uid + ".dcm")).string().c_str()).good());
    DcmItem* setup = nullptr;
    ASSERT_TRUE(format.getDataset()->findAndGetSequenceItem(DCM_PatientSetupSequence, setup, 0).good());
    OFString value;
    ASSERT_TRUE(setup->findAndGetOFString(DCM_PatientPosition, value).good());
    EXPECT_EQ(value, "HFP");
    ASSERT_TRUE(setup->findAndGetOFString(DCM_PatientSetupLabel, value).good());
    EXPECT_EQ(value, "HFP");
}

TEST(VmatExportTest, FffPlanRoundTripsAsNonStandardFluence) {
    const SyntheticArc synth = makeSyntheticSequence();
    Plan plan = vmatPlan(synth.settings);
    Machine machine;
    MachineMeta meta;
    meta.name = "TestFFF";
    meta.SAD = 1000.0;
    meta.fluenceMode = "FFF";
    machine.setMeta(meta);
    plan.setMachine(machine);

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_vmat_fff";
    const ScopedTempDir cleanup{dir};
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportVmatPlan(plan, synth.sequence, DicomContext{}, dir.string(), &uid));

    DicomImporter importer;
    const auto imported = importer.importRTPlan((dir / ("RP." + uid + ".dcm")).string());
    ASSERT_NE(imported, nullptr);
    ASSERT_EQ(imported->beams.size(), 2u);
    for (const auto& b : imported->beams) EXPECT_TRUE(b.fff);
}

} // namespace optirad::tests
