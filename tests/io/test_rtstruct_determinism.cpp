#include <gtest/gtest.h>
#include "io/DicomImporter.hpp"
#include "geometry/StructureSet.hpp"
#include "geometry/Structure.hpp"
#include "geometry/Volume.hpp"

#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace optirad::tests {

// Regression test for the RT-STRUCT data race: DCMTK's DcmItem/DcmSequenceOfItems
// accessors lazily mutate internal list state, so parsing ROI items from TBB worker
// threads used to produce different contour/voxel data on every run of the same file.
// RTStructParser now copies each DCMTK item sequentially and parses the private
// copies in parallel, so repeated parses of the same file must be bit-identical.
namespace {

constexpr int kRepeats = 3;  // full parse + rasterization of JOHN_DOE takes ~2 s each

// Parse the clinical RTSTRUCT and rasterize it onto the CT grid, returning the
// per-structure voxel index lists (the exact data downstream Dij/objectives consume).
std::map<std::string, std::vector<size_t>> parseAndRasterize(const std::filesystem::path& dir) {
    DicomImporter importer;
    EXPECT_TRUE(importer.loadDirectory(dir.string()));

    const auto ct = importer.importCTVolume();
    EXPECT_NE(ct, nullptr);
    const auto structures = importer.importStructuresWithContours();
    EXPECT_NE(structures, nullptr);
    if (!ct || !structures) return {};

    structures->rasterizeContours(ct->getGrid());

    std::map<std::string, std::vector<size_t>> out;
    for (size_t i = 0; i < structures->getCount(); ++i) {
        const Structure* s = structures->getStructure(i);
        if (s) out[s->getName()] = s->getVoxelIndices();
    }
    return out;
}

} // namespace

TEST(RTStructDeterminismTest, RepeatedParsesRasterizeIdentically) {
    const std::filesystem::path dir =
        std::filesystem::path(OPTIRAD_DATA_DIR) / "dicom" / "JOHN_DOE";
    if (!std::filesystem::exists(dir)) GTEST_SKIP() << "JOHN_DOE test data not available";

    // kRepeats (not 10) keeps the suite runtime around a few seconds; the race was
    // visible on nearly every run, so three identical passes is a strong check.
    const auto reference = parseAndRasterize(dir);
    ASSERT_FALSE(reference.empty());
    ASSERT_GE(reference.size(), 40u);

    // Single-threaded reference values from the pre-fix audit (taskset -c 0).
    const auto bodyIt = reference.find("BODY");
    ASSERT_NE(bodyIt, reference.end());
    EXPECT_EQ(bodyIt->second.size(), 1943057u) << "BODY rasterization changed";

    for (int run = 0; run < kRepeats; ++run) {
        const auto parsed = parseAndRasterize(dir);
        ASSERT_EQ(parsed.size(), reference.size()) << "run " << run;
        for (const auto& [name, voxels] : reference) {
            const auto it = parsed.find(name);
            ASSERT_NE(it, parsed.end()) << name << " missing in run " << run;
            EXPECT_EQ(it->second, voxels) << "nondeterministic rasterization for " << name
                                          << " (run " << run << ")";
        }
    }
}

TEST(RTStructDeterminismTest, ContourGeometryIsStable) {
    const std::filesystem::path dir =
        std::filesystem::path(OPTIRAD_DATA_DIR) / "dicom" / "JOHN_DOE";
    if (!std::filesystem::exists(dir)) GTEST_SKIP() << "JOHN_DOE test data not available";

    DicomImporter importer;
    ASSERT_TRUE(importer.loadDirectory(dir.string()));

    const auto first = importer.importStructuresWithContours();
    ASSERT_NE(first, nullptr);
    const auto second = importer.importStructuresWithContours();
    ASSERT_NE(second, nullptr);

    ASSERT_EQ(first->getCount(), second->getCount());
    for (size_t i = 0; i < first->getCount(); ++i) {
        const Structure* a = first->getStructure(i);
        const Structure* b = second->getStructure(i);
        ASSERT_NE(a, nullptr);
        ASSERT_NE(b, nullptr);
        EXPECT_EQ(a->getName(), b->getName());
        ASSERT_EQ(a->getContourCount(), b->getContourCount()) << a->getName();
        for (size_t c = 0; c < a->getContourCount(); ++c) {
            EXPECT_EQ(a->getContours()[c].points, b->getContours()[c].points)
                << a->getName() << " contour " << c;
        }
    }
}

} // namespace optirad::tests
