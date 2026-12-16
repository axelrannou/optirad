#include "core/workflow/PlanAnalysis.hpp"
#include "gui/AppState.hpp"
#include "gui/panels/DoseStatsCsv.hpp"
#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <numeric>
#include <sstream>

using namespace optirad;

namespace {

Grid makeGrid(size_t nz, double originZ = 0.0, double spacingZ = 1.0) {
    Grid grid;
    grid.setDimensions(1, 1, nz);
    grid.setSpacing(1.0, 1.0, spacingZ);
    grid.setOrigin({0.0, 0.0, originZ});
    return grid;
}

PatientData makePatient(const Grid& grid) {
    PatientData patient;
    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    patient.setCTVolume(std::move(ct));
    auto structures = std::make_unique<StructureSet>();
    auto organ = std::make_unique<Structure>();
    organ->setName("PTV");
    organ->setType("TARGET");
    std::vector<size_t> indices(grid.getNumVoxels());
    std::iota(indices.begin(), indices.end(), 0);
    organ->setVoxelIndices(indices);
    structures->addStructure(std::move(organ));
    patient.setStructureSet(std::move(structures));
    return patient;
}

std::shared_ptr<DoseMatrix> makeDose(const Grid& grid, const std::vector<double>& values) {
    auto dose = std::make_shared<DoseMatrix>();
    dose->setGrid(grid);
    dose->allocate();
    std::copy(values.begin(), values.end(), dose->data());
    return dose;
}

} // namespace

TEST(PlanAnalysis, CommonCoverageUsesIdenticalAnatomyAndRecomputesAllMetrics) {
    auto full = makeGrid(5);
    auto cropped = makeGrid(3, 1.0);
    auto patient = makePatient(full);
    auto fullDose = makeDose(full, {0, 20, 40, 60, 100});
    auto croppedDose = makeDose(cropped, {20, 40, 60});
    const std::vector<Grid> grids{full, cropped};
    auto fullStats = PlanAnalysis::computeStats(*fullDose, patient, full, 40, grids);
    auto croppedStats = PlanAnalysis::computeStats(*croppedDose, patient, cropped, 40, grids);
    ASSERT_EQ(fullStats.size(), 1u);
    ASSERT_EQ(croppedStats.size(), 1u);
    const auto& s = fullStats.front();
    EXPECT_EQ(s.sortedDoses, croppedStats.front().sortedDoses);
    EXPECT_EQ(s.sortedDoses, (std::vector<double>{20, 40, 60}));
    EXPECT_EQ(s.numVoxels, 3u);
    EXPECT_EQ(s.totalStructureVoxels, 5u);
    EXPECT_DOUBLE_EQ(s.coveragePercent(), 60);
    EXPECT_DOUBLE_EQ(s.minDose, 20);
    EXPECT_DOUBLE_EQ(s.maxDose, 60);
    EXPECT_DOUBLE_EQ(s.meanDose, 40);
    EXPECT_NEAR(s.stdDose, std::sqrt(800.0 / 3), 1e-10);
    EXPECT_NEAR(s.d2, 59.2, 1e-10);
    EXPECT_NEAR(s.d5, 58, 1e-10);
    EXPECT_DOUBLE_EQ(s.d50, 40);
    EXPECT_NEAR(s.d95, 22, 1e-10);
    EXPECT_NEAR(s.d98, 20.8, 1e-10);
    EXPECT_DOUBLE_EQ(s.v20, 100);
    EXPECT_NEAR(s.v40, 200.0 / 3, 1e-10);
    EXPECT_NEAR(s.v50, 100.0 / 3, 1e-10);
    EXPECT_NEAR(s.v60, 100.0 / 3, 1e-10);
    EXPECT_NEAR(s.conformityIndex, 2.0 / 3, 1e-10);
    EXPECT_NEAR(s.homogeneityIndex, 0.96, 1e-10);
    const auto curves = PlanAnalysis::computeDVHCurves(fullStats, 60, 4);
    ASSERT_EQ(curves.size(), 1u);
    EXPECT_NEAR(curves.front().volumes[2], 200.0 / 3, 1e-5);
}

TEST(PlanAnalysis, DifferentResolutionInterpolatesOnCTCentresAndRetainsZeros) {
    auto full = makeGrid(5);
    auto coarse = makeGrid(2, 1, 2);
    auto patient = makePatient(full);
    auto dose = makeDose(coarse, {0, 40});
    auto stats = PlanAnalysis::computeStats(*dose, patient, coarse, 60, {full, coarse});
    ASSERT_EQ(stats.size(), 1u);
    // Half-voxel edge support is preserved, rather than extrapolating missing dose.
    EXPECT_EQ(stats.front().sortedDoses, (std::vector<double>{0, 0, 20, 40, 40}));
    EXPECT_EQ(stats.front().numVoxels, 5u);
    EXPECT_DOUBLE_EQ(stats.front().coveragePercent(), 100);
}

TEST(PlanAnalysis, ShiftedAndReversedGridUsesPhysicalIntersection) {
    auto full = makeGrid(5);
    auto reversed = makeGrid(3, 3);
    reversed.setImageOrientation({1, 0, 0, 0, -1, 0});
    auto patient = makePatient(full);
    auto fullDose = makeDose(full, {0, 20, 40, 60, 100});
    auto reversedDose = makeDose(reversed, {60, 40, 20});
    auto a = PlanAnalysis::computeStats(*fullDose, patient, full, 60, {full, reversed});
    auto b = PlanAnalysis::computeStats(*reversedDose, patient, reversed, 60, {full, reversed});
    ASSERT_EQ(a.size(), 1u);
    ASSERT_EQ(b.size(), 1u);
    EXPECT_EQ(a.front().sortedDoses, (std::vector<double>{20, 40, 60}));
    EXPECT_EQ(a.front().sortedDoses, b.front().sortedDoses);
}

TEST(PlanAnalysis, NoCommonCoverageOmitsStatisticsRatherThanReportingZeroDose) {
    auto full = makeGrid(5);
    auto disjoint = makeGrid(2, 10);
    auto patient = makePatient(full);
    auto dose = makeDose(full, {0, 20, 40, 60, 100});
    auto stats = PlanAnalysis::computeStats(*dose, patient, full, 60, {full, disjoint});
    EXPECT_TRUE(stats.empty());
    EXPECT_TRUE(PlanAnalysis::computeDVHCurves(stats, 100).empty());
}

TEST(PlanAnalysis, SingleDoseKeepsExistingSampling) {
    auto full = makeGrid(5);
    auto patient = makePatient(full);
    auto dose = makeDose(full, {0, 20, 40, 60, 100});
    auto stats = PlanAnalysis::computeStats(*dose, patient, full);
    ASSERT_EQ(stats.size(), 1u);
    EXPECT_EQ(stats.front().numVoxels, 5u);
    EXPECT_DOUBLE_EQ(stats.front().meanDose, 44);
    EXPECT_DOUBLE_EQ(stats.front().coveragePercent(), 100);
}

TEST(PlanAnalysis, GuiCacheRefreshesWhenLoadedDoseSetChanges) {
    auto full = makeGrid(5);
    auto cropped = makeGrid(3, 1);
    auto patient = makePatient(full);
    GuiAppState state;
    state.doseStore.addDose("Full", makeDose(full, {0, 20, 40, 60, 100}),
                            std::make_shared<Grid>(full));
    ASSERT_EQ(state.getOrComputeStats(0, patient).size(), 1u);
    EXPECT_EQ(state.getOrComputeStats(0, patient).front().numVoxels, 5u);
    state.doseStore.addDose("Imported", makeDose(cropped, {20, 40, 60}),
                            std::make_shared<Grid>(cropped));
    const auto a = state.getOrComputeStats(0, patient);
    const auto b = state.getOrComputeStats(1, patient);
    EXPECT_EQ(a.front().numVoxels, 3u);
    EXPECT_EQ(a.front().sortedDoses, b.front().sortedDoses);
    auto narrow = makeGrid(1, 2);
    state.doseStore.addDose("Third", makeDose(narrow, {40}), std::make_shared<Grid>(narrow));
    EXPECT_EQ(state.getOrComputeStats(0, patient).front().numVoxels, 1u);
    EXPECT_EQ(state.getOrComputeStats(1, patient).front().numVoxels, 1u);
    EXPECT_EQ(state.getOrComputeStats(2, patient).front().numVoxels, 1u);
    state.doseStore.removeDose(2);
    EXPECT_EQ(state.getOrComputeStats(0, patient).front().numVoxels, 3u);
    state.doseStore.removeDose(1);
    EXPECT_EQ(state.getOrComputeStats(0, patient).front().numVoxels, 5u);
    EXPECT_DOUBLE_EQ(state.getOrComputeStats(0, patient, 20).front().conformityIndex, 0.8);
    EXPECT_DOUBLE_EQ(state.getOrComputeStats(0, patient, 60).front().conformityIndex, 0.4);
}

// The GPU dose path stores the fluence images and the convolution kernel in float32, so a physically
// zeroed region can interpolate to a tiny negative (the reported BODY Min(Gy) = -7.2e-16 artefact).
// Statistics must never report a negative dose; the other metrics keep the sampled values.
TEST(PlanAnalysis, NegativeInterpolationFloorIsClampedToZeroInMinDose) {
    auto full = makeGrid(5);
    auto patient = makePatient(full);
    const double eps = -7.23369e-16;
    auto dose = makeDose(full, {eps, 0.0, 20.0, 40.0, 60.0});
    auto stats = PlanAnalysis::computeStats(*dose, patient, full, 60);
    ASSERT_EQ(stats.size(), 1u);
    EXPECT_DOUBLE_EQ(stats.front().minDose, 0.0);
    EXPECT_FALSE(std::signbit(stats.front().minDose)) << "min must not print as negative zero";
    EXPECT_DOUBLE_EQ(stats.front().maxDose, 60.0);
    // The sampled values themselves are untouched (mean/std keep the raw samples).
    EXPECT_EQ(stats.front().sortedDoses.front(), eps);

    // A real dose is unaffected by the clamp.
    auto positive = makeDose(full, {1.0, 2.0, 3.0, 4.0, 5.0});
    auto positiveStats = PlanAnalysis::computeStats(*positive, patient, full, 60);
    ASSERT_EQ(positiveStats.size(), 1u);
    EXPECT_DOUBLE_EQ(positiveStats.front().minDose, 1.0);
}

TEST(PlanAnalysis, CsvExportsSampleCountAndFullStructureCoverage) {
    auto full = makeGrid(5);
    auto cropped = makeGrid(3, 1);
    auto patient = makePatient(full);
    auto dose = makeDose(full, {0, 20, 40, 60, 100});
    auto stats = PlanAnalysis::computeStats(*dose, patient, full, 60, {cropped});
    auto path = std::filesystem::path(testing::TempDir()) / "optirad_plan_analysis_stats.csv";
    {
        std::ofstream out(path);
        ASSERT_TRUE(out);
        writeDoseStatsCsvHeader(out);
        writeDoseStatsCsvRows(out, "Full", stats);
    }
    std::ifstream in(path);
    std::string header, row;
    std::getline(in, header);
    std::getline(in, row);
    EXPECT_NE(header.find("TotalStructureVoxels,Coverage(%)"), std::string::npos);
    EXPECT_EQ(row.substr(0, 18), "Full,PTV,TARGET,3,");
    EXPECT_NE(header.find("Vol(cm3),ID(Gy*cm3),BodySource,PaddickCI,R50,GI,DSC,VRI(cm3),V50(cm3),VTVdg(cm3),Note"),
              std::string::npos);    // The pre-existing columns keep their positions; the plan-quality family is APPENDED after
    // Coverage(%). The appended tail is hand-derived for this fixture (1 mm isotropic CT voxels ⇒
    // 0.001 cm³ each; 3 sampled target doses {20,40,60}; the 5-voxel dose grid holds
    // {0,20,40,60,100}, isodose counts are taken over that whole grid, and — since the CI-family
    // fix — so is V_TV: the CT target mask {0..4} resamples to all 5 dose voxels):
    //   Vol(cm3)   = 3 × 0.001                        = 0.003   (CT sampling, unchanged)
    //   ID(Gy*cm3) = (20+40+60) × 0.001                = 0.12    (CT sampling, unchanged)
    //   BodySource = "" (PTV is not external)
    //   V_TV = 5 dose voxels = 0.005; V_RI (>=60) = 2 = 0.002; V_TV,RI = 2 = 0.002
    //   PaddickCI  = 0.002² / (0.005 × 0.002)          = 0.4
    //   V_50% (>=30) = 3 voxels = 0.003
    //   R50        = 0.003 / 0.005                     = 0.6
    //   V_PI per level (dose-lattice values {0,20,40,60,100}) at thresholds 60,54,48,42,36,30,24,
    //                18,12:  2, 2, 2, 2, 3, 3, 3, 4, 4
    //   V_RI per level: identical counts, so every term is 1
    //   GI         = 9
    //   DSC        = (V_100%/V_50%)^(1/3) = (2/3)^(1/3) = 0.87358
    //   VRI(cm3)   = 0.002      V50(cm3) = 0.003
    //   Note       = "" — the dose lattice CAN resolve this target, so there is nothing to flag.
    //     The trailing comma is that empty field; it is part of the row's width.
    const std::string tail = ",0.003,0.12,,0.4,0.6,9,0.87358,0.002,0.003,0.005,";
    EXPECT_EQ(row.substr(row.size() - tail.size()), tail);
    in.close();
    std::filesystem::remove(path);
}

namespace {

/// A deliberately strict, quote-aware CSV reader: it splits on commas outside double quotes and
/// refuses the file if any row's field count differs from the header's. That refusal is exactly
/// what `pandas.read_csv` does (for the current per-structure header width: "Expected 32 fields,
/// saw 2"), so a file that parses here parses there — the check the export needs is uniform width,
/// not just "the numbers are in there".
struct CsvTable {
    std::vector<std::string> header;
    std::vector<std::vector<std::string>> rows;
    bool uniform = false;
    std::string error;

    int columnIndex(const std::string& name) const {
        for (size_t i = 0; i < header.size(); ++i)
            if (header[i] == name) return static_cast<int>(i);
        return -1;
    }
    const std::string& cell(size_t row, const std::string& name) const {
        static const std::string kEmpty;
        const int c = columnIndex(name);
        if (c < 0 || row >= rows.size() || static_cast<size_t>(c) >= rows[row].size())
            return kEmpty;
        return rows[row][static_cast<size_t>(c)];
    }
};

CsvTable readCsvStrictly(const std::filesystem::path& path) {
    CsvTable t;
    std::ifstream in(path);
    if (!in) { t.error = "cannot open " + path.string(); return t; }
    std::string line;
    bool first = true;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) {
            // A blank line is not a record in either file; anything else of the wrong width is.
            t.error += "blank line in " + path.filename().string() + "; ";
            continue;
        }
        std::vector<std::string> fields;
        std::string field;
        bool quoted = false;
        for (size_t i = 0; i < line.size(); ++i) {
            const char c = line[i];
            if (quoted) {
                if (c == '"' && i + 1 < line.size() && line[i + 1] == '"') { field += '"'; ++i; }
                else if (c == '"') quoted = false;
                else field += c;
            } else if (c == '"') {
                quoted = true;
            } else if (c == ',') {
                fields.push_back(field);
                field.clear();
            } else {
                field += c;
            }
        }
        fields.push_back(field);
        if (quoted) { t.error += "unterminated quote; "; }

        if (first) {
            t.header = std::move(fields);
            first = false;
            continue;
        }
        if (fields.size() != t.header.size()) {
            t.error += "Expected " + std::to_string(t.header.size()) + " fields, saw " +
                       std::to_string(fields.size()) + "; ";
        }
        t.rows.push_back(std::move(fields));
    }
    t.uniform = t.error.empty() && !first;
    return t;
}

} // namespace

// The course-level aggregate lives in a SIBLING file, so the per-structure table keeps one width
// end to end and both files parse with a standard reader.
TEST(PlanAnalysis, CsvCourseLevelAggregateGoesToASiblingFile) {
    auto grid = makeGrid(4);
    auto patient = makePatient(grid);            // one TARGET structure called PTV
    auto* ss = patient.getStructureSet();
    auto body = std::make_unique<Structure>();
    body->setName("BODY");
    body->setType("EXTERNAL");
    body->setPreRasterized(true);                // generated-body convention
    std::vector<size_t> all(4);
    std::iota(all.begin(), all.end(), 0);
    body->setVoxelIndices(all);
    ss->addStructure(std::move(body));

    auto dose = makeDose(grid, {60, 60, 60, 60});
    const auto stats = PlanAnalysis::computeStats(*dose, patient, grid, 60);
    ASSERT_EQ(stats.size(), 2u);
    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60, false);
    ASSERT_TRUE(q.valid);

    const auto statsPath =
        std::filesystem::path(testing::TempDir()) / "optirad_plan_quality_stats.csv";
    const std::filesystem::path qualityPath{planQualityCsvPath(statsPath.string())};
    // The sibling path must sit next to the stats file and keep its extension.
    EXPECT_EQ(qualityPath.filename().string(), "optirad_plan_quality_stats_PlanQuality.csv");

    {
        std::ofstream out(statsPath);
        ASSERT_TRUE(out);
        writeDoseStatsCsvHeader(out);
        writeDoseStatsCsvRows(out, "Uniform", stats);
    }
    {
        std::ofstream out(qualityPath);
        ASSERT_TRUE(out);
        writePlanQualityCsvHeader(out);
        writePlanQualityCsvRow(out, "Uniform", q);
    }

    // ── The per-structure file must parse: every row exactly as wide as the header ──
    const auto table = readCsvStrictly(statsPath);
    EXPECT_TRUE(table.uniform) << table.error
        << " — the per-structure table is what downstream consumers load; a key/value or comment "
           "line appended to it makes the whole file unparseable";
    EXPECT_EQ(table.header.size(), 32u);
    ASSERT_EQ(table.rows.size(), 2u);
    // Rows follow structure-set order: PTV first, then BODY. Integral dose comes from the BODY
    // row: 4 voxels * 60 Gy * 0.001 cm3 = 0.24 Gy*cm3.
    EXPECT_EQ(table.cell(1, "Structure"), "BODY");
    EXPECT_EQ(table.cell(1, "ID(Gy*cm3)"), "0.24");
    EXPECT_EQ(table.cell(1, "BodySource"), "generated-body");
    // A non-external structure must have an EMPTY provenance field, not a guessed one: an
    // integral-dose number whose provenance is visible only elsewhere can be lifted out of
    // context and compared against a vendor number measured on a real EXTERNAL contour.
    EXPECT_EQ(table.cell(0, "Structure"), "PTV");
    EXPECT_EQ(table.cell(0, "BodySource"), "");
    EXPECT_EQ(table.cell(0, "Type"), "TARGET");

    // ── The sibling file must parse too, and carry the course-level numbers ──
    const auto qt = readCsvStrictly(qualityPath);
    EXPECT_TRUE(qt.uniform) << qt.error;
    EXPECT_EQ(qt.header.size(), 22u);
    ASSERT_EQ(qt.rows.size(), 1u);
    EXPECT_EQ(qt.cell(0, "Dose"), "Uniform");
    EXPECT_EQ(qt.cell(0, "Valid"), "1");
    EXPECT_EQ(qt.cell(0, "IntegralDose(Gy*cm3)"), "0.24");
    EXPECT_EQ(qt.cell(0, "BodySource"), "generated-body");
    // Target = all 4 voxels, dose 60 Gy everywhere ⇒ perfect conformity, R50 = 1, GI = 9.
    EXPECT_EQ(qt.cell(0, "PaddickCI"), "1");
    EXPECT_EQ(qt.cell(0, "R50"), "1");
    EXPECT_EQ(qt.cell(0, "GI"), "9");
    EXPECT_EQ(qt.cell(0, "TargetWellCovered"), "1");
    // The reported volumes must reproduce the reported ratios, or the numbers are unauditable.
    // Here the CT and dose grids coincide, so both target volumes are 0.004 cm³.
    EXPECT_EQ(qt.cell(0, "TargetVolDoseGrid(cm3)"), "0.004");
    EXPECT_NEAR(std::stod(qt.cell(0, "PaddickCI")),
                std::pow(std::stod(qt.cell(0, "VRI(cm3)")), 2.0) /
                    (std::stod(qt.cell(0, "TargetVolDoseGrid(cm3)")) *
                     std::stod(qt.cell(0, "VRI(cm3)"))),
                1e-12)
        << "V_TV,RI = V_RI here (the whole grid is at the prescription), so CI = V_RI / V_TV";
    EXPECT_NEAR(std::stod(qt.cell(0, "R50")),
                std::stod(qt.cell(0, "V50(cm3)")) /
                    std::stod(qt.cell(0, "TargetVolDoseGrid(cm3)")),
                1e-12);

    std::filesystem::remove(statsPath);
    std::filesystem::remove(qualityPath);
}

// An unavailable aggregate must still produce a parseable row, with EMPTY measurement fields: a
// reader must not be able to mistake "not computed" for "measured zero".
TEST(PlanAnalysis, CsvPlanQualityInvalidRowParsesWithEmptyFields) {
    const auto path =
        std::filesystem::path(testing::TempDir()) / "optirad_plan_quality_invalid_PlanQuality.csv";
    {
        std::ofstream out(path);
        ASSERT_TRUE(out);
        writePlanQualityCsvHeader(out);
        writePlanQualityCsvRow(out, "NoBody", PlanQualityIndices{});
    }
    const auto qt = readCsvStrictly(path);
    EXPECT_TRUE(qt.uniform) << qt.error;
    ASSERT_EQ(qt.rows.size(), 1u);
    EXPECT_EQ(qt.cell(0, "Valid"), "0");
    EXPECT_EQ(qt.cell(0, "IntegralDose(Gy*cm3)"), "");
    EXPECT_EQ(qt.cell(0, "PaddickCI"), "");
    EXPECT_NE(qt.cell(0, "Note").find("unavailable"), std::string::npos);
    std::filesystem::remove(path);
}

// targetWellCovered is a flag the reader needs exactly when the aggregate is least trustworthy, so
// it must reach every output surface — the CSV column and the CLI printer, not only the struct.
TEST(PlanAnalysis, TargetWellCoveredIsSurfacedInCsvAndPrinter) {
    const auto path =
        std::filesystem::path(testing::TempDir()) / "optirad_plan_quality_flag_PlanQuality.csv";
    PlanQualityIndices q;
    q.valid = true;
    q.targetWellCovered = false;
    q.targetName = "Brain-PTV";
    {
        std::ofstream out(path);
        ASSERT_TRUE(out);
        writePlanQualityCsvHeader(out);
        writePlanQualityCsvRow(out, "Fallback", q);
    }
    const auto qt = readCsvStrictly(path);
    ASSERT_TRUE(qt.uniform) << qt.error;
    EXPECT_EQ(qt.cell(0, "Valid"), "1");
    EXPECT_EQ(qt.cell(0, "TargetWellCovered"), "0");
    std::filesystem::remove(path);

    std::ostringstream os;
    PlanAnalysis::printPlanQualityIndices(q, os);
    const std::string text = os.str();
    EXPECT_NE(text.find("Target well covered: NO"), std::string::npos) << text;
}

// The "not measurable on this grid" reason must reach BOTH CSVs, and the aggregate's Note must be
// the SPECIFIC reason rather than the generic one. The generic wording is actively misleading in
// this case: the target HAS indices, they were zeroed because the dose grid cannot resolve it, and
// "needs one target with indices" sends the reader looking for a missing structure.
TEST(PlanAnalysis, UnmeasurableTargetReasonReachesBothCsvs) {
    // CT 1 mm / dose 2 mm with the target on CT slice 3: no dose voxel centre rounds to it, so the
    // resampled mask is empty even though the target is fully covered at 60 Gy.
    Grid ct;
    ct.setDimensions(2, 2, 6);
    ct.setSpacing(1.0, 1.0, 1.0);
    ct.setOrigin({0.0, 0.0, 0.0});
    Grid dg;
    dg.setDimensions(1, 1, 3);
    dg.setSpacing(2.0, 2.0, 2.0);
    dg.setOrigin({0.0, 0.0, 0.0});

    PatientData patient;
    auto vol = std::make_unique<Volume<int16_t>>();
    vol->setGrid(ct);
    vol->allocate();
    patient.setCTVolume(std::move(vol));
    auto ss = std::make_unique<StructureSet>();
    auto add = [&](const char* name, const char* type, std::vector<size_t> vox, bool pre) {
        auto s = std::make_unique<Structure>();
        s->setName(name);
        s->setType(type);
        s->setVoxelIndices(std::move(vox));
        s->setPreRasterized(pre);
        ss->addStructure(std::move(s));
    };
    add("PTV", "TARGET", {4, 5, 6, 7}, false);   // CT slice z = 3, between dose planes 2 and 4
    std::vector<size_t> all(24);
    std::iota(all.begin(), all.end(), 0);
    add("BODY", "EXTERNAL", all, true);
    patient.setStructureSet(std::move(ss));

    auto dose = makeDose(dg, {60.0, 60.0, 60.0});
    const auto stats = PlanAnalysis::computeStats(*dose, patient, dg, 60.0);
    const auto p = std::find_if(stats.begin(), stats.end(),
                                [](const StructureDoseStats& s) { return s.name == "PTV"; });
    ASSERT_NE(p, stats.end());
    ASSERT_FALSE(p->indicesUnavailableReason.empty())
        << "the fixture must reproduce the empty dose-lattice mask";

    const auto q = PlanAnalysis::computePlanQualityIndices(stats, 60.0, false);
    ASSERT_FALSE(q.valid);

    const auto statsPath =
        std::filesystem::path(testing::TempDir()) / "optirad_unmeasurable_stats.csv";
    const auto qualityPath =
        std::filesystem::path(planQualityCsvPath(statsPath.string()));
    {
        std::ofstream out(statsPath);
        ASSERT_TRUE(out);
        writeDoseStatsCsvHeader(out);
        writeDoseStatsCsvRows(out, "Coarse", stats);
    }
    {
        std::ofstream out(qualityPath);
        ASSERT_TRUE(out);
        writePlanQualityCsvHeader(out);
        writePlanQualityCsvRow(out, "Coarse", q);
    }

    const auto st = readCsvStrictly(statsPath);
    EXPECT_TRUE(st.uniform) << st.error;
    EXPECT_EQ(st.header.size(), 32u);
    const size_t ptvRow = [&]() -> size_t {
        for (size_t i = 0; i < st.rows.size(); ++i)
            if (st.cell(i, "Structure") == "PTV") return i;
        return st.rows.size();
    }();
    ASSERT_LT(ptvRow, st.rows.size());
    EXPECT_NE(st.cell(ptvRow, "Note").find("thinner than the dose voxels"), std::string::npos)
        << "the per-structure Note must carry the reason: " << st.cell(ptvRow, "Note");
    // A measurable structure must have an EMPTY note, not a guessed one.
    for (size_t i = 0; i < st.rows.size(); ++i)
        if (st.cell(i, "Structure") == "BODY") EXPECT_EQ(st.cell(i, "Note"), "");

    const auto qt = readCsvStrictly(qualityPath);
    EXPECT_TRUE(qt.uniform) << qt.error;
    ASSERT_EQ(qt.rows.size(), 1u);
    EXPECT_EQ(qt.cell(0, "Valid"), "0");
    EXPECT_EQ(qt.cell(0, "PaddickCI"), "");
    EXPECT_EQ(qt.cell(0, "Note").find("needs one target with indices"), std::string::npos)
        << "the generic reason must not be used when a specific one exists: " << qt.cell(0, "Note");
    EXPECT_NE(qt.cell(0, "Note").find("thinner than the dose voxels"), std::string::npos)
        << qt.cell(0, "Note");
    EXPECT_NE(qt.cell(0, "Note").find("PTV"), std::string::npos)
        << "the aggregate note must name the target: " << qt.cell(0, "Note");

    std::filesystem::remove(statsPath);
    std::filesystem::remove(qualityPath);
}

// The CSV half of the assumed-prescription surface. The printer half lives in
// `PlanQualityIndices.AssumedPrescriptionIsLabelledAsAssumedEverywhere`; this one is here because
// the CSV writers and the strict reader are what this binary links.
//
// `PrescriptionIsAssumed` is a separate column rather than a suffix on the number so that
// `Prescription(Gy)` stays parseable as a double. Both rows below carry the identical 60 Gy; only
// the provenance differs, and a reader who cannot see that difference is one copy-paste away from
// quoting an invented divisor as a plan fact.
TEST(PlanAnalysis, AssumedPrescriptionIsFlaggedInCsv) {
    PlanQualityIndices assumed;
    assumed.valid = true;
    assumed.prescribedDoseGy = PlanQualityIndices::kDefaultPrescriptionGy;
    assumed.prescriptionIsFallback = true;
    assumed.targetName = "PTV";
    PlanQualityIndices stated = assumed;
    stated.prescriptionIsFallback = false;

    const auto path =
        std::filesystem::path(testing::TempDir()) / "optirad_rx_fallback_PlanQuality.csv";
    {
        std::ofstream out(path);
        ASSERT_TRUE(out);
        writePlanQualityCsvHeader(out);
        writePlanQualityCsvRow(out, "assumed", assumed);
        writePlanQualityCsvRow(out, "stated", stated);
    }
    const auto qt = readCsvStrictly(path);
    ASSERT_TRUE(qt.uniform) << qt.error;
    ASSERT_EQ(qt.rows.size(), 2u);
    EXPECT_EQ(qt.cell(0, "Prescription(Gy)"), "60");
    EXPECT_EQ(qt.cell(0, "PrescriptionIsAssumed"), "1");
    EXPECT_EQ(qt.cell(1, "Prescription(Gy)"), "60");
    EXPECT_EQ(qt.cell(1, "PrescriptionIsAssumed"), "0");
    std::filesystem::remove(path);

    // An INVALID aggregate leaves the column empty like every other measurement field: with no
    // indices computed, no divisor was ever applied, so neither "assumed" nor "stated" is true.
    const auto bad = std::filesystem::path(testing::TempDir()) / "optirad_rx_invalid_PlanQuality.csv";
    {
        std::ofstream out(bad);
        ASSERT_TRUE(out);
        writePlanQualityCsvHeader(out);
        writePlanQualityCsvRow(out, "NoTarget", PlanQualityIndices{});
    }
    const auto bt = readCsvStrictly(bad);
    ASSERT_TRUE(bt.uniform) << bt.error;
    EXPECT_EQ(bt.cell(0, "PrescriptionIsAssumed"), "");
    std::filesystem::remove(bad);
}
