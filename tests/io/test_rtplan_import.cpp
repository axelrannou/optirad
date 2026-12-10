#include <gtest/gtest.h>
#include "io/DicomExporter.hpp"
#include "io/DicomImporter.hpp"
#include "io/MachineLoader.hpp"
#include "core/workflow/ArcPipeline.hpp"
#include "core/workflow/ImportedPlanConverter.hpp"
#include "core/workflow/PlanBuilder.hpp"
#include "core/Beam.hpp"
#include "core/ImportedPlan.hpp"
#include "core/Plan.hpp"
#include "core/PatientData.hpp"
#include "core/Stf.hpp"
#include "geometry/Volume.hpp"
#include "../ScopedTempDir.hpp"

#ifdef OPTIRAD_HAS_DCMTK
#include <dcmtk/dcmdata/dctk.h>
#endif

#include <filesystem>
#include <iostream>

namespace optirad::tests {

TEST(RTPlanImportTest, ExportedStepAndShootPlanRoundTrips) {
    Plan plan;
    Machine machine;
    MachineMeta meta;
    meta.name = "Test";
    meta.SAD = 1000.0;
    machine.setMeta(meta);
    plan.setMachine(machine);
    plan.setNumOfFractions(30);

    Stf stf;
    Beam beam;
    beam.setGantryAngle(40.0);
    beam.setSAD(1000.0);
    beam.setIsocenter({-12.5, 30.0, 7.25});
    stf.addBeam(beam);

    LeafSequenceResult seq;
    seq.leafPairBoundariesZ = {-5.0, 0.0, 5.0};
    const double weights[] = {10.0, 20.0};
    for (int s = 0; s < 2; ++s) {
        Aperture segment;
        segment.bankA = {-10.0 + s, -8.0};
        segment.bankB = {10.0, 6.0 - s};
        segment.weight = weights[s];
        segment.segmentIndex = s;
        seq.segments.push_back(segment);
    }
    seq.totalMU = 30.0;

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_roundtrip";
    // Registered before the first ASSERT_* so the fixture is removed on every exit path.
    const ScopedTempDir cleanup{dir};
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportRTPlan(plan, stf, {seq}, DicomContext{}, dir.string(), &uid));

    DicomImporter importer;
    const auto imported = importer.importRTPlan((dir / ("RP." + uid + ".dcm")).string());
    ASSERT_NE(imported, nullptr);
    EXPECT_EQ(imported->numFractions, 30);
    ASSERT_EQ(imported->beams.size(), 1u);
    const ImportedBeam& b = imported->beams[0];
    EXPECT_FALSE(b.isArc);
    EXPECT_NEAR(b.controlPoints.front().gantryAngle, 40.0, 1e-6);
    EXPECT_NEAR(b.isocenter[0], -12.5, 1e-3);
    EXPECT_NEAR(b.isocenter[2], 7.25, 1e-3);
    EXPECT_NEAR(b.controlPoints.back().cumulativeWeight, 1.0, 1e-9);
    EXPECT_EQ(b.leafBoundaries, seq.leafPairBoundariesZ);

    const auto back = ImportedPlanConverter::toLeafSequences(*imported, plan);
    ASSERT_EQ(back.size(), 1u);
    ASSERT_EQ(back[0].segments.size(), 2u);
    for (int s = 0; s < 2; ++s) {
        EXPECT_NEAR(back[0].segments[s].weight, weights[s], 1e-3);
        EXPECT_NEAR(back[0].segments[s].bankA[0], seq.segments[s].bankA[0], 1e-6);
        EXPECT_NEAR(back[0].segments[s].bankB[1], seq.segments[s].bankB[1], 1e-6);
    }
}

TEST(RTPlanImportTest, ClinicalVmatLungPlan) {
    const std::filesystem::path dir = std::filesystem::path(OPTIRAD_DATA_DIR) / "dicom" / "JOHN_DOE_LUNG";
    if (!std::filesystem::exists(dir)) GTEST_SKIP() << "JOHN_DOE_LUNG test data not available";

    DicomImporter importer;
    ASSERT_TRUE(importer.loadDirectory(dir.string()));
    const auto imported = importer.importRTPlan();
    ASSERT_NE(imported, nullptr);

    EXPECT_EQ(imported->numFractions, 33);
    EXPECT_EQ(imported->patientPosition, "HFS");
    ASSERT_EQ(imported->beams.size(), 2u);
    EXPECT_FALSE(imported->hasMultipleIsocenters());
    for (const auto& b : imported->beams) {
        EXPECT_TRUE(b.isArc);
        EXPECT_FALSE(b.fff);
        EXPECT_EQ(b.leafBoundaries.size(), 61u);
        EXPECT_EQ(b.controlPoints.front().bankA.size(), 60u);
        EXPECT_NEAR(b.controlPoints.back().cumulativeWeight, 1.0, 1e-9);
        EXPECT_NEAR(b.collimatorAngle, 45.0, 1e-6);
    }
    EXPECT_NEAR(imported->beams[0].metersetMU, 206.0, 1.0);
    EXPECT_NEAR(imported->beams[1].metersetMU, 204.5, 1.0);

    const VmatSettings vmat = ImportedPlanConverter::toVmatSettings(*imported);
    ASSERT_EQ(vmat.arcs.size(), 2u);
    EXPECT_NEAR(vmat.arcs[0].span(), 208.0, 0.5);
    EXPECT_NE(vmat.arcs[0].clockwise, vmat.arcs[1].clockwise);

    Plan plan;
    plan.setMachine(MachineLoader::load("photons", "TrueBeamSTx_6X"));
    plan.setNumOfFractions(imported->numFractions);
    const ArcSequenceResult seq = ImportedPlanConverter::toArcSequence(*imported, plan);
    ASSERT_FALSE(seq.controlPoints.empty());
    EXPECT_DOUBLE_EQ(seq.controlPoints.front().geometry.collimatorAngle, 45.0);
    const double expectedWeight = (206.0 + 204.5) / plan.machineMuPerWeight();
    EXPECT_NEAR(seq.totalMU, expectedWeight, 0.01 * expectedWeight);
    EXPECT_GT(seq.totalTimeSec, 0.0);

    // The machine file matches the plan's MLC; its 45-degree collimator angle is supported.
    for (const auto& w : ImportedPlanConverter::validate(*imported, plan.getMachine())) {
        EXPECT_EQ(w.find("leaf"), std::string::npos) << w;
        EXPECT_EQ(w.find("SAD"), std::string::npos) << w;
        EXPECT_EQ(w.find("collimator"), std::string::npos) << w;
    }
}

TEST(RTPlanImportTest, SuggestsMachineFromBeamMode) {
    auto planWith = [](std::vector<std::pair<double, bool>> beams) {
        ImportedPlan plan;
        for (const auto& [energy, fff] : beams) {
            ImportedBeam b;
            b.radiationType = "PHOTON";
            b.nominalEnergy = energy;
            b.fff = fff;
            b.controlPoints.resize(2);
            plan.beams.push_back(b);
        }
        return plan;
    };
    EXPECT_EQ(ImportedPlanConverter::suggestMachine(planWith({{6.0, false}, {6.0, false}})), "TrueBeamSTx_6X");
    EXPECT_EQ(ImportedPlanConverter::suggestMachine(planWith({{6.0, true}, {6.0, true}})), "TrueBeamSTx_6FFF");
    EXPECT_EQ(ImportedPlanConverter::suggestMachine(planWith({{6.0, true}, {6.0, false}})), "");
    EXPECT_EQ(ImportedPlanConverter::suggestMachine(planWith({{10.0, true}})), "");

    const ImportedPlan fffPlan = planWith({{6.0, true}});
    PlanConfig config;
    ImportedPlanConverter::applyToPlanConfig(fffPlan, config);
    EXPECT_EQ(config.machineName, "TrueBeamSTx_6FFF");

    const Machine fffMachine = MachineLoader::load("photons", "TrueBeamSTx_6FFF");
    for (const auto& w : ImportedPlanConverter::validate(fffPlan, fffMachine))
        EXPECT_EQ(w.find("flatten"), std::string::npos) << w;
    const Machine flatMachine = MachineLoader::load("photons", "TrueBeamSTx_6X");
    bool warned = false;
    for (const auto& w : ImportedPlanConverter::validate(fffPlan, flatMachine)) warned |= w.find("flatten") != std::string::npos;
    EXPECT_TRUE(warned);
}

namespace {

/// Copies the first `count` CT slices of `srcDir` into `dstDir` with
/// PatientPosition (0018,5100) replaced by `position`, and returns the copied
/// paths. DCMTK does the patching in memory and saves to the scratch directory,
/// so no `.bak` files are ever left next to the source data (a stray `.bak` in
/// the directory would be scanned as an extra slice and double the slice count).
/// The copies keep every other attribute of the original slices, so the series
/// is a real clinical CT apart from the position being asserted.
std::vector<std::filesystem::path> copyCtSlicesWithPosition(const std::filesystem::path& srcDir,
                                                           const std::filesystem::path& dstDir,
                                                           const std::string& position,
                                                           size_t count) {
    std::filesystem::remove_all(dstDir);
    std::filesystem::create_directories(dstDir);
    std::vector<std::filesystem::path> out;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(srcDir)) {
        if (out.size() >= count) break;
        if (!entry.is_regular_file()) continue;
        DcmFileFormat fileFormat;
        if (!fileFormat.loadFile(entry.path().c_str()).good()) continue;
        DcmDataset* ds = fileFormat.getDataset();
        OFString modality;
        ds->findAndGetOFString(DCM_Modality, modality);
        if (modality != "CT") continue;
        ds->putAndInsertString(DCM_PatientPosition, position.c_str());
        const auto dst = dstDir / entry.path().filename();
        if (!fileFormat.saveFile(dst.c_str()).good()) continue;
        out.push_back(dst);
    }
    return out;
}

/// The scratch-directory guard itself lives in `tests/ScopedTempDir.hpp` so the
/// other DICOM tests share one implementation.

} // namespace

// The DICOM context carries the CT series' PatientPosition so the RT Plan exports
// can copy it, and it carries the SAME value the CT geometry does. JOHN_DOE's own
// CT is HFS, which is also the fallback the importer applies when a series omits
// the tag — asserting HFS would therefore pass even with the plumbing deleted. So
// this test asserts against a patient whose CT genuinely states a non-default
// position: JOHN_DOE's slices re-tagged FFS in a scratch directory.
TEST(RTPlanImportTest, ContextCarriesCtPatientPosition) {
    const auto srcDir = std::filesystem::path(OPTIRAD_DATA_DIR) / "dicom" / "JOHN_DOE";
    if (!std::filesystem::exists(srcDir)) GTEST_SKIP() << "JOHN_DOE test data not available";

    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_ffs_patient";
    // Registered before the first ASSERT_* so the fixture is removed on every
    // exit path, not only the one that reaches the bottom of the test.
    const ScopedTempDir cleanup{dir};
    const auto slices = copyCtSlicesWithPosition(srcDir, dir, "FFS", 3);
    ASSERT_EQ(slices.size(), 3u) << "could not build the FFS fixture in " << dir;

    DicomImporter importer;
    ASSERT_TRUE(importer.loadDirectory(dir.string()));
    const auto patient = importer.importPatient(dir.string());
    ASSERT_NE(patient, nullptr);
    const auto ct = importer.importCTVolume();   // the authoritative, post-sort read
    ASSERT_NE(ct, nullptr);

    // Both consumers of the single read agree, and neither falls back: the GUI
    // shows the Grid's copy, the RT Plan exports write the context's copy.
    EXPECT_EQ(importer.getContext().patientPosition, "FFS");
    EXPECT_EQ(ct->getGrid().getPatientPosition(), "FFS");

    // The context's value reaches a static RT Plan export, which is the whole
    // point of carrying it.
    Plan plan;
    Machine machine;
    MachineMeta meta;
    meta.name = "Test";
    meta.SAD = 1000.0;
    machine.setMeta(meta);
    plan.setMachine(machine);
    plan.setNumOfFractions(30);
    Stf stf;
    Beam beam;
    beam.setGantryAngle(0.0);
    beam.setSAD(1000.0);
    stf.addBeam(beam);
    LeafSequenceResult seq;
    seq.leafPairBoundariesZ = {-5.0, 5.0};
    Aperture segment;
    segment.bankA = {-10.0};
    segment.bankB = {10.0};
    segment.weight = 1.0;
    seq.segments.push_back(segment);
    seq.totalMU = 1.0;

    const auto outDir = dir / "export";
    std::string uid;
    ASSERT_TRUE(DicomExporter().exportRTPlan(plan, stf, {seq}, importer.getContext(), outDir.string(), &uid));
    DcmFileFormat exported;
    ASSERT_TRUE(exported.loadFile((outDir / ("RP." + uid + ".dcm")).c_str()).good());
    DcmItem* setup = nullptr;
    ASSERT_TRUE(exported.getDataset()->findAndGetSequenceItem(DCM_PatientSetupSequence, setup, 0).good());
    ASSERT_NE(setup, nullptr);
    OFString exportedPos;
    ASSERT_TRUE(setup->findAndGetOFString(DCM_PatientPosition, exportedPos).good());
    EXPECT_EQ(std::string(exportedPos.c_str()), "FFS");

    // A context built without an import keeps the same default, so an export
    // never writes an empty position.
    EXPECT_EQ(DicomContext{}.patientPosition, "HFS");
}

// ============================================================================
// Fraction-count cross-check (Burdenko-019 class): warning-only, no behaviour change
// ============================================================================

namespace {

// Exports a plan with the given fraction count and prescription, patches the exported file's
// first FractionGroupSequence item with a DosePerFraction (300A,0087) value when non-null, and
// returns the importer's verdict. DosePerFraction is absent from this DCMTK's dictionary, so it
// is written by raw tag with an explicit VR, mirroring how the importer reads it back.
std::shared_ptr<ImportedPlan> importPlanWithDosePerFraction(const std::filesystem::path& dir, int numFractions,
                                            double prescribedDose, const char* dosePerFraction) {
    Plan plan;
    Machine machine;
    MachineMeta meta;
    meta.name = "Test";
    meta.SAD = 1000.0;
    machine.setMeta(meta);
    plan.setMachine(machine);
    plan.setNumOfFractions(numFractions);
    plan.setPrescribedDose(prescribedDose);

    Stf stf;
    Beam beam;
    beam.setGantryAngle(0.0);
    beam.setSAD(1000.0);
    beam.setIsocenter({0.0, 0.0, 0.0});
    stf.addBeam(beam);

    LeafSequenceResult seq;
    seq.leafPairBoundariesZ = {-5.0, 0.0, 5.0};
    Aperture segment;
    segment.bankA = {-10.0, -8.0};
    segment.bankB = {10.0, 6.0};
    segment.weight = 1.0;
    segment.segmentIndex = 0;
    seq.segments.push_back(segment);
    seq.totalMU = 1.0;

    std::string uid;
    if (!DicomExporter().exportRTPlan(plan, stf, {seq}, DicomContext{}, dir.string(), &uid))
        return nullptr;
    const std::filesystem::path file = dir / ("RP." + uid + ".dcm");
    if (dosePerFraction) {
        DcmFileFormat ff;
        if (ff.loadFile(file.c_str()).bad()) return nullptr;
        DcmItem* fg = nullptr;
        if (ff.getDataset()->findAndGetSequenceItem(DCM_FractionGroupSequence, fg, 0).bad())
            return nullptr;
        static const DcmTagKey kDosePerFraction(0x300a, 0x0087);
        auto* el = new DcmDecimalString(kDosePerFraction);
        el->putString(dosePerFraction);
        if (fg->insert(el, OFTrue).bad()) { delete el; return nullptr; }
        if (ff.saveFile(file.c_str(), EXS_LittleEndianExplicit).bad()) return nullptr;
    }
    DicomImporter importer;
    return importer.importRTPlan(file.string());
}

bool hasFractionMismatchWarning(const ImportedPlan& p) {
    for (const auto& w : p.warnings)
        if (w.find("fraction count disagrees") != std::string::npos) return true;
    return false;
}

} // namespace

// The 019 failure mode: NumberOfFractionsPlanned far below prescription/DosePerFraction. The
// importer must warn and must NOT change the header count it reports (auto-correction is a
// clinical decision).
TEST(RTPlanImportTest, WarnsWhenDosePerFractionDisagreesWithFractionCount) {
    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_fracmismatch";
    const ScopedTempDir cleanup{dir};
    std::filesystem::create_directories(dir);
    // 3 header fractions, 67.65 Gy at 2.04 Gy/fraction implies 33.
    auto p = importPlanWithDosePerFraction(dir, 3, 67.65, "2.04");
    ASSERT_NE(p, nullptr);
    EXPECT_TRUE(hasFractionMismatchWarning(*p));
    EXPECT_EQ(p->numFractions, 3);  // unchanged: warning only
}

// Consistent sources must stay silent, within a 1 % tolerance band on both sides.
TEST(RTPlanImportTest, NoFractionWarningWhenDosePerFractionAgrees) {
    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_fracagree";
    const ScopedTempDir cleanup{dir};
    std::filesystem::create_directories(dir);
    auto p = importPlanWithDosePerFraction(dir, 30, 60.0, "2.0");
    ASSERT_NE(p, nullptr);
    EXPECT_FALSE(hasFractionMismatchWarning(*p));

    const auto dir2 = std::filesystem::temp_directory_path() / "optirad_test_rtplan_fracagree2";
    const ScopedTempDir cleanup2{dir2};
    std::filesystem::create_directories(dir2);
    // 0.5 % disagreement is inside the tolerance and must not warn.
    p = importPlanWithDosePerFraction(dir2, 30, 60.3, "2.0");
    ASSERT_NE(p, nullptr);
    EXPECT_FALSE(hasFractionMismatchWarning(*p));
}

// Plans without DosePerFraction (all cohort RTPLANs) cannot be cross-checked and must not warn.
TEST(RTPlanImportTest, NoFractionWarningWithoutDosePerFraction) {
    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_fracnodpf";
    const ScopedTempDir cleanup{dir};
    std::filesystem::create_directories(dir);
    auto p = importPlanWithDosePerFraction(dir, 30, 60.0, nullptr);
    ASSERT_NE(p, nullptr);
    EXPECT_FALSE(hasFractionMismatchWarning(*p));
    EXPECT_EQ(p->numFractions, 30);
}

// The 1 % tolerance is a strict ">", so a disagreement of exactly 1 % must stay silent and one
// hair past it must warn. The numbers are chosen so every step is exact in binary floating point:
// 200.0 / 2.0 = 100.0 implied vs 99 header fractions gives diff = 1.0 and 0.01 * 100.0 = 1.0
// exactly (both values are representable), pinning the boundary without float noise.
TEST(RTPlanImportTest, FractionToleranceBoundaryIsExact) {
    const auto dir = std::filesystem::temp_directory_path() / "optirad_test_rtplan_fractol";
    const ScopedTempDir cleanup{dir};
    std::filesystem::create_directories(dir);
    auto p = importPlanWithDosePerFraction(dir, 99, 200.0, "2.0");
    ASSERT_NE(p, nullptr);
    EXPECT_FALSE(hasFractionMismatchWarning(*p));  // exactly 1 %: inside the tolerance

    const auto dir2 = std::filesystem::temp_directory_path() / "optirad_test_rtplan_fractol2";
    const ScopedTempDir cleanup2{dir2};
    std::filesystem::create_directories(dir2);
    // 200.02 / 2.0 = 100.01 implied vs 99: diff 1.01 > 1.0001 % of implied.
    p = importPlanWithDosePerFraction(dir2, 99, 200.02, "2.0");
    ASSERT_NE(p, nullptr);
    EXPECT_TRUE(hasFractionMismatchWarning(*p));
}

// ============================================================================
// Arc-asymmetry guard: delivered dose per MU must follow the DICOM fluence ratio
// ============================================================================

// Regression guard for the arc-reconstruction geometry, motivated by the "arc1 defect" audit: the
// vendor plan of Burdenko-001 delivers a different dose on each arc because the two arcs sample
// different central-axis fluence, and every test written before the audit was blind to an error
// there (a uniform scale cancels out of every relative check). The audit compared the arc1/arc0
// isocenter DOSE ratio of the isolated arcs (each delivered with its own imported MU) against the
// ratio of the per-control-point central-bixel fluence integrals read from the DICOM RT Plan:
// DICOM 1.44351 vs OptiRad 1.44029 (-0.23 %), measured on the audit's dose model — machine
// TrueBeamSTx_6X with the leaf-transmission floor applied (the audit predates the
// apply_leaf_transmission opt-in), bixelWidth 3.0 mm, 2.5 mm dose grid, integrated leaf motion.
// This test reproduces that configuration (opting into the transmission explicitly) so the
// established constants stay meaningful. The band is a single +/-1 % assertion around the DICOM value
// (see kDicomFluenceRatio below for its convention and provenance): wide enough for interpolation and
// leaf-motion modelling, narrow enough that a swapped or mis-scaled arc reconstruction (which moved the
// ratio by tens of percent) cannot pass.
TEST(RTPlanImportTest, ArcRatioAtIsocenterMatchesDicomFluenceRatio) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled (computeSequenceDose runs the matrix-free path)";
#endif
    const std::filesystem::path dir = std::filesystem::path(OPTIRAD_DATA_DIR) / "dicom" / "Burdenko-001";
    if (!std::filesystem::exists(dir)) GTEST_SKIP() << "Burdenko-001 test data not available";

    DicomImporter importer;
    std::shared_ptr<PatientData> patient = importer.importAll(dir.string());
    ASSERT_NE(patient, nullptr);
    const ImportedPlan* imported = patient->getImportedPlan();
    ASSERT_NE(imported, nullptr);

    PlanConfig config;
    ImportedPlanConverter::applyToPlanConfig(*imported, config);  // TrueBeamSTx_6X, bixelWidth 3.0
    auto plan = PlanBuilder::build(config, patient).plan;
    ASSERT_NE(plan, nullptr);

    // Reproduce the audit's dose model: the shipped file carries leaf_transmission = 0.018 but the
    // opt-in switch is off by default, so enable it on the plan's machine copy.
    Machine machine = plan->getMachine();
    MachineGeometry geometry = machine.getGeometry();
    geometry.applyLeafTransmission = true;
    machine.setGeometry(geometry);
    plan->setMachine(machine);
    ASSERT_DOUBLE_EQ(plan->getMachine().getGeometry().effectiveLeafTransmission(), 0.018);

    ArcSequenceResult full = ImportedPlanConverter::toArcSequence(*imported, *plan);
    ASSERT_GE(full.controlPoints.size(), 2u);

    // Split the reconstructed sequence back into its arcs. The bound check is part of the guard: this
    // imported plan is two-arc, so an arcIndex outside [0, 2) means the reconstruction mislabelled or
    // left an arc unset, which is exactly the defect class being detected. Indexing a size_t into a
    // 2-element array would be silent memory corruption instead of a clean failure.
    ArcSequenceResult arc[2];
    for (const auto& cp : full.controlPoints) {
        ASSERT_LT(cp.geometry.arcIndex, 2u) << "arc reconstruction produced an arc index outside [0, 2)";
        arc[cp.geometry.arcIndex].controlPoints.push_back(cp);
    }
    ASSERT_FALSE(arc[0].controlPoints.empty());
    ASSERT_FALSE(arc[1].controlPoints.empty());

    auto isoDose = [&](ArcSequenceResult sequence, double& result) {
        double mu = 0.0;
        for (const auto& cp : sequence.controlPoints) mu += cp.mu;
        ASSERT_GT(mu, 0.0);
        sequence.totalMU = mu;
        auto grid = std::make_unique<Grid>(
            Grid::createDoseGrid(patient->getGrid(), std::array<double, 3>{2.5, 2.5, 2.5}));
        ArcOptimizationConfig cfg;
        cfg.base.targetDose = plan->getPrescribedDose();
        const ArcPipelineResult out =
            ArcPipeline::computeSequenceDose(std::move(sequence), *plan, *patient, *grid, cfg);
        const auto& iso = plan->getStfProperties().isoCenters;
        ASSERT_FALSE(iso.empty());
        const Vec3 v = grid->patientToVoxel(iso.front());
        result = out.dose->interpolateAt(v[0], v[1], v[2]);
    };

    double isoArc0 = 0.0, isoArc1 = 0.0;
    isoDose(arc[0], isoArc0);
    isoDose(arc[1], isoArc1);
    ASSERT_GT(isoArc0, 0.0);
    ASSERT_GT(isoArc1, 0.0);

    const double ratio = isoArc1 / isoArc0;
    // Provenance of kDicomFluenceRatio (audit round "/tmp/arc1", 2026-12; the scratch paths are gone, the
    // quantities are not):
    //   kDicomFluenceRatio = 1.44351 — the reference. The MU-weighted ratio of the per-control-point
    //     central-bixel fluence integrals of the two arcs, read straight from the DICOM RTPLAN. The audit
    //     probe reproduced it to 1.443509. Integration convention matters: right-endpoint gives 1.454811,
    //     trapezoidal 1.449405, left-endpoint 1.444028, so a future correction must state which convention
    //     it uses rather than silently re-derive a nearby number.
    //   OptiRad's iso DOSE ratio (arc1/arc0, each arc delivered with its own imported MU) was 1.44029 on
    //     the audit's dose model, i.e. -0.23 % against the reference; the audit's per-arc iso doses were
    //     43.368563 and 30.111011 Gy. The iso DOSE-per-MU ratio (each arc normalized by its own MU) was
    //     1.37269 — a different quantity, easily confused with the first.
    // The band is a single assertion: +/-1 % around the reference, i.e. [1.42907, 1.45795]. It admits every
    // integration convention above (widest, right-endpoint, is +0.78 %) and interpolation/leaf-motion noise,
    // while a swapped or mis-scaled arc reconstruction — which moved the ratio by tens of percent — still
    // fails, as does a +5 % arc1 error.
    const double kDicomFluenceRatio = 1.44351;
    RecordProperty("arc_ratio_at_isocenter", ratio);
    RecordProperty("dicom_central_bixel_fluence_ratio", kDicomFluenceRatio);
    EXPECT_NEAR(ratio, kDicomFluenceRatio, 0.01 * kDicomFluenceRatio)
        << "arc1/arc0 isocenter dose ratio drifted from the DICOM central-bixel fluence ratio: the arc "
        << "reconstruction lost or gained arc1 fluence relative to arc0";
}

} // namespace optirad::tests
