#include <gtest/gtest.h>
#include "io/DicomExporter.hpp"
#include "core/Beam.hpp"
#include "core/Plan.hpp"
#include "core/Stf.hpp"
#include "../ScopedTempDir.hpp"

#include <dcmtk/dcmdata/dctk.h>
#include <filesystem>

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

} // namespace

TEST(DicomExporterTest, MachineMuPerWeightFollowsTheMatRadCalibration) {
    EXPECT_NEAR(planWith(1000.0, 30).machineMuPerWeight(), 100.0 / 30.0, 1e-12);
    EXPECT_NEAR(planWith(800.0, 1).machineMuPerWeight(), 64.0, 1e-12);
    EXPECT_NEAR(planWith(0.0, 0).machineMuPerWeight(), 100.0, 1e-12);   // unknown SAD / fractions
}

TEST(DicomExporterTest, BeamMetersetIsMachineMuPerFraction) {
    const Plan plan = planWith(1000.0, 30);
    Stf stf;
    Beam beam;
    beam.setGantryAngle(0.0);
    beam.setSAD(1000.0);
    stf.addBeam(beam);

    LeafSequenceResult seq;
    seq.beamIndex = 0;
    for (int s = 0; s < 2; ++s) {
        Aperture segment;
        segment.bankA = {-10.0, -10.0};
        segment.bankB = {10.0, 10.0};
        segment.weight = 15.0;
        segment.segmentIndex = s;
        seq.segments.push_back(segment);
    }
    seq.totalMU = 30.0;   // weight units: whole course
    seq.leafPairBoundariesZ = {-5.0, 0.0, 5.0};

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_export";
    // Registered before the first ASSERT_* so the fixture is removed on every exit path.
    const ScopedTempDir cleanup{dir};
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportRTPlan(plan, stf, {seq}, DicomContext{}, dir.string(), &uid));
    const auto file = dir / ("RP." + uid + ".dcm");
    ASSERT_TRUE(std::filesystem::exists(file));

    DcmFileFormat format;
    ASSERT_TRUE(format.loadFile(file.c_str()).good());
    DcmItem* fractionGroup = nullptr;
    DcmItem* referencedBeam = nullptr;
    auto* dataset = format.getDataset();
    ASSERT_TRUE(dataset->findAndGetSequenceItem(DCM_FractionGroupSequence, fractionGroup, 0).good());
    ASSERT_TRUE(fractionGroup->findAndGetSequenceItem(DCM_ReferencedBeamSequence, referencedBeam, 0).good());
    OFString meterset;
    ASSERT_TRUE(referencedBeam->findAndGetOFString(DCM_BeamMeterset, meterset).good());
    EXPECT_NEAR(std::stod(meterset.c_str()), 100.0, 1e-3);   // 30 x 100 MU / 30 fractions

    // Control point weights stay relative: the last cumulative weight equals the final one.
    DcmItem* beamItem = nullptr;
    ASSERT_TRUE(dataset->findAndGetSequenceItem(DCM_BeamSequence, beamItem, 0).good());
    OFString finalWeight, lastWeight;
    ASSERT_TRUE(beamItem->findAndGetOFString(DCM_FinalCumulativeMetersetWeight, finalWeight).good());
    DcmItem* lastControlPoint = nullptr;
    ASSERT_TRUE(beamItem->findAndGetSequenceItem(DCM_ControlPointSequence, lastControlPoint, -1).good());
    ASSERT_TRUE(lastControlPoint->findAndGetOFString(DCM_CumulativeMetersetWeight, lastWeight).good());
    EXPECT_NEAR(std::stod(lastWeight.c_str()), std::stod(finalWeight.c_str()), 1e-6);
}

// The static (SMLC) export must carry the same tolerance-table, patient-setup and
// dose-reference modules as the VMAT export, built by the same helpers.
TEST(DicomExporterTest, StaticExportCarriesToleranceSetupAndDoseReferenceModules) {
    Plan plan = planWith(1000.0, 30);
    plan.setPrescribedDose(2.0);
    StfProperties props;
    props.setGantryAngles(std::vector<double>{0.0});
    props.setUniformIsoCenter(std::array<double, 3>{1.5, -2.5, 3.5});
    plan.setStfProperties(props);

    Stf stf;
    Beam beam;
    beam.setGantryAngle(0.0);
    beam.setSAD(1000.0);
    stf.addBeam(beam);

    LeafSequenceResult seq;
    seq.beamIndex = 0;
    Aperture segment;
    segment.bankA = {-10.0};
    segment.bankB = {10.0};
    segment.weight = 15.0;
    segment.segmentIndex = 0;
    seq.segments.push_back(segment);
    seq.totalMU = 30.0;
    seq.leafPairBoundariesZ = {-5.0, 5.0};

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_modules";
    const ScopedTempDir cleanup{dir};
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportRTPlan(plan, stf, {seq}, DicomContext{}, dir.string(), &uid));

    DcmFileFormat format;
    ASSERT_TRUE(format.loadFile((dir / ("RP." + uid + ".dcm")).c_str()).good());
    DcmItem* dataset = format.getDataset();

    // ── Tolerance Table Sequence: table 1 with the machine tolerances ──
    DcmItem* tol = nullptr;
    ASSERT_TRUE(dataset->findAndGetSequenceItem(DCM_ToleranceTableSequence, tol, 0).good());
    OFString value;
    ASSERT_TRUE(tol->findAndGetOFString(DCM_ToleranceTableNumber, value).good());
    EXPECT_EQ(value, "1");
    ASSERT_TRUE(tol->findAndGetOFString(DCM_ToleranceTableLabel, value).good());
    EXPECT_EQ(value, "OptiRad");
    ASSERT_TRUE(tol->findAndGetOFString(DCM_GantryAngleTolerance, value).good());
    EXPECT_EQ(value, "0.1");
    ASSERT_TRUE(tol->findAndGetOFString(DCM_BeamLimitingDeviceAngleTolerance, value).good());
    EXPECT_EQ(value, "0.1");
    ASSERT_TRUE(tol->findAndGetOFString(DCM_PatientSupportAngleTolerance, value).good());
    EXPECT_EQ(value, "1");
    DcmItem* bldTol = nullptr;
    ASSERT_TRUE(tol->findAndGetSequenceItem(DCM_BeamLimitingDeviceToleranceSequence, bldTol, 2).good());
    ASSERT_TRUE(bldTol->findAndGetOFString(DCM_BeamLimitingDevicePositionTolerance, value).good());
    EXPECT_EQ(value, "2");   // MLCX

    // ── Patient Setup Sequence: one HFS setup ──
    DcmItem* setup = nullptr;
    ASSERT_TRUE(dataset->findAndGetSequenceItem(DCM_PatientSetupSequence, setup, 0).good());
    ASSERT_TRUE(setup->findAndGetOFString(DCM_PatientSetupNumber, value).good());
    EXPECT_EQ(value, "1");
    ASSERT_TRUE(setup->findAndGetOFString(DCM_PatientSetupLabel, value).good());
    EXPECT_EQ(value, "HFS");
    ASSERT_TRUE(setup->findAndGetOFString(DCM_PatientPosition, value).good());
    EXPECT_EQ(value, "HFS");

    // ── Dose Reference Sequence: isocenter target with the prescription ──
    DcmItem* doseRef = nullptr;
    ASSERT_TRUE(dataset->findAndGetSequenceItem(DCM_DoseReferenceSequence, doseRef, 0).good());
    ASSERT_TRUE(doseRef->findAndGetOFString(DCM_DoseReferenceNumber, value).good());
    EXPECT_EQ(value, "1");
    ASSERT_TRUE(doseRef->findAndGetOFString(DCM_DoseReferenceStructureType, value).good());
    EXPECT_EQ(value, "COORDINATES");
    ASSERT_TRUE(doseRef->findAndGetOFString(DCM_DoseReferenceDescription, value).good());
    EXPECT_EQ(value, "Isocenter");
    ASSERT_TRUE(doseRef->findAndGetOFString(DCM_DoseReferenceType, value).good());
    EXPECT_EQ(value, "TARGET");
    OFString coords, uidValue;
    ASSERT_TRUE(doseRef->findAndGetOFStringArray(DCM_DoseReferencePointCoordinates, coords).good());
    EXPECT_EQ(coords, "1.5\\-2.5\\3.5");
    ASSERT_TRUE(doseRef->findAndGetOFString(DCM_DoseReferenceUID, uidValue).good());
    EXPECT_FALSE(uidValue.empty());
    OFString rx;
    ASSERT_TRUE(doseRef->findAndGetOFString(DCM_TargetPrescriptionDose, rx).good());
    EXPECT_NEAR(std::stod(rx.c_str()), 2.0, 1e-6);

    // ── Every beam references the table and the setup ──
    DcmItem* beamItem = nullptr;
    ASSERT_TRUE(dataset->findAndGetSequenceItem(DCM_BeamSequence, beamItem, 0).good());
    ASSERT_TRUE(beamItem->findAndGetOFString(DCM_ReferencedToleranceTableNumber, value).good());
    EXPECT_EQ(value, "1");
    ASSERT_TRUE(beamItem->findAndGetOFString(DCM_ReferencedPatientSetupNumber, value).good());
    EXPECT_EQ(value, "1");
}

// Without a prescription the conditional dose-reference item stays absent (a type 1C
// Target Prescription Dose would otherwise be empty).
TEST(DicomExporterTest, StaticExportOmitsDoseReferenceWithoutPrescription) {
    Plan plan = planWith(1000.0, 30);
    Stf stf;
    Beam beam;
    beam.setGantryAngle(0.0);
    beam.setSAD(1000.0);
    stf.addBeam(beam);
    LeafSequenceResult seq;
    seq.beamIndex = 0;
    Aperture segment;
    segment.bankA = {-10.0};
    segment.bankB = {10.0};
    segment.weight = 1.0;
    seq.segments.push_back(segment);
    seq.totalMU = 1.0;
    seq.leafPairBoundariesZ = {-5.0, 5.0};

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_norx";
    const ScopedTempDir cleanup{dir};
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportRTPlan(plan, stf, {seq}, DicomContext{}, dir.string(), &uid));
    DcmFileFormat format;
    ASSERT_TRUE(format.loadFile((dir / ("RP." + uid + ".dcm")).c_str()).good());
    DcmElement* elt = nullptr;
    EXPECT_TRUE(format.getDataset()->findAndGetElement(DCM_DoseReferenceSequence, elt).bad() || !elt);
    DcmElement* tol = nullptr;
    EXPECT_TRUE(format.getDataset()->findAndGetElement(DCM_ToleranceTableSequence, tol).good() && tol);
}

// The Patient Setup Sequence carries the position from the DICOM context, not a hard-coded HFS:
// asserting Head-Supine for an FFS/HFP patient would put a wrong value on a treatment file.
TEST(DicomExporterTest, StaticExportCarriesContextPatientPosition) {
    Plan plan = planWith(1000.0, 30);
    Stf stf;
    Beam beam;
    beam.setGantryAngle(0.0);
    beam.setSAD(1000.0);
    stf.addBeam(beam);
    LeafSequenceResult seq;
    seq.beamIndex = 0;
    Aperture segment;
    segment.bankA = {-10.0};
    segment.bankB = {10.0};
    segment.weight = 1.0;
    seq.segments.push_back(segment);
    seq.totalMU = 1.0;
    seq.leafPairBoundariesZ = {-5.0, 5.0};

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_position";
    const ScopedTempDir cleanup{dir};

    // Default context: HFS.
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportRTPlan(plan, stf, {seq}, DicomContext{}, dir.string(), &uid));
    DcmFileFormat defaultFormat;
    ASSERT_TRUE(defaultFormat.loadFile((dir / ("RP." + uid + ".dcm")).c_str()).good());
    DcmItem* defaultSetup = nullptr;
    ASSERT_TRUE(defaultFormat.getDataset()->findAndGetSequenceItem(DCM_PatientSetupSequence, defaultSetup, 0).good());
    OFString value;
    ASSERT_TRUE(defaultSetup->findAndGetOFString(DCM_PatientPosition, value).good());
    EXPECT_EQ(value, "HFS");
    ASSERT_TRUE(defaultSetup->findAndGetOFString(DCM_PatientSetupLabel, value).good());
    EXPECT_EQ(value, "HFS");

    // A non-HFS CT position reaches both attributes of the setup.
    DicomContext ctx;
    ctx.patientPosition = "FFS";
    std::string uidFfs;
    ASSERT_TRUE(DicomExporter().exportRTPlan(plan, stf, {seq}, ctx, dir.string(), &uidFfs));
    DcmFileFormat ffsFormat;
    ASSERT_TRUE(ffsFormat.loadFile((dir / ("RP." + uidFfs + ".dcm")).c_str()).good());
    DcmItem* ffsSetup = nullptr;
    ASSERT_TRUE(ffsFormat.getDataset()->findAndGetSequenceItem(DCM_PatientSetupSequence, ffsSetup, 0).good());
    ASSERT_TRUE(ffsSetup->findAndGetOFString(DCM_PatientPosition, value).good());
    EXPECT_EQ(value, "FFS");
    ASSERT_TRUE(ffsSetup->findAndGetOFString(DCM_PatientSetupLabel, value).good());
    EXPECT_EQ(value, "FFS");
}

} // namespace optirad::tests
