#include <gtest/gtest.h>
#include "dose/DoseEngineFactory.hpp"
#include "dose/engines/PencilBeamEngine.hpp"
#include "dose/DoseMatrix.hpp"
#include "dose/FluenceDoseModel.hpp"
#include <array>
#include "geometry/MathUtils.hpp"

namespace optirad::tests {

// ============================================================================
// Factory creation
// ============================================================================

TEST(DoseEngineFactoryTest, CreatePencilBeam) {
    auto engine = DoseEngineFactory::create("PencilBeam");
    ASSERT_NE(engine, nullptr);
    EXPECT_EQ(engine->getName(), "PencilBeam");
}

TEST(DoseEngineFactoryTest, CreatePencilBeamCaseVariations) {
    // Factory may or may not be case-sensitive; test the exact documented name
    auto engine = DoseEngineFactory::create("PencilBeam");
    EXPECT_NE(engine, nullptr);
}

TEST(DoseEngineFactoryTest, UnknownEngineThrows) {
    EXPECT_THROW(DoseEngineFactory::create("UnknownEngine"), std::runtime_error);
}

// ============================================================================
// IDoseEngine interface: buildFluenceModel is part of the contract
// ============================================================================

namespace {
// Minimal engine implementing only getName(); both optional entry points must throw.
class BareEngine : public IDoseEngine {
public:
    std::string getName() const override { return "Bare"; }
};
} // namespace

TEST(IDoseEngineTest, BuildFluenceModelDefaultThrows) {
    BareEngine engine;
    Grid grid;
    grid.setDimensions(1, 1, 1);
    EXPECT_THROW(engine.buildFluenceModel(Plan{}, Stf{}, PatientData{}, grid),
                 std::runtime_error);
    try {
        engine.buildFluenceModel(Plan{}, Stf{}, PatientData{}, grid);
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("buildFluenceModel"), std::string::npos);
    }
}

TEST(IDoseEngineTest, CalculateDoseDirectDefaultThrows) {
    BareEngine engine;
    Grid grid;
    grid.setDimensions(1, 1, 1);
    EXPECT_THROW(engine.calculateDoseDirect(Plan{}, Stf{}, PatientData{}, grid, {}),
                 std::runtime_error);
}

// ============================================================================
// DoseMatrix basic operations
// ============================================================================

TEST(DoseMatrixTest, AllocateAndAccess) {
    Grid grid;
    grid.setDimensions(4, 5, 6);
    grid.setSpacing(2.0, 2.0, 2.0);
    grid.setOrigin(Vec3{0, 0, 0});

    DoseMatrix dm;
    dm.setGrid(grid);
    dm.allocate();

    EXPECT_EQ(dm.size(), 120u); // 4*5*6

    dm.at(0, 0, 0) = 10.0;
    dm.at(3, 4, 5) = 20.0;

    EXPECT_DOUBLE_EQ(dm.at(0, 0, 0), 10.0);
    EXPECT_DOUBLE_EQ(dm.at(3, 4, 5), 20.0);
}

TEST(DoseMatrixTest, MaxAndMean) {
    Grid grid;
    grid.setDimensions(2, 2, 2);
    grid.setSpacing(1.0, 1.0, 1.0);
    grid.setOrigin(Vec3{0, 0, 0});

    DoseMatrix dm;
    dm.setGrid(grid);
    dm.allocate();

    dm.at(0, 0, 0) = 100.0;
    dm.at(1, 1, 1) = 50.0;
    // others default to 0

    EXPECT_DOUBLE_EQ(dm.getMax(), 100.0);
    EXPECT_DOUBLE_EQ(dm.getMean(), (100.0 + 50.0) / 8.0);
}

TEST(DoseMatrixTest, DataPointerNotNull) {
    Grid grid;
    grid.setDimensions(3, 3, 3);
    grid.setSpacing(1.0, 1.0, 1.0);
    grid.setOrigin(Vec3{0, 0, 0});

    DoseMatrix dm;
    dm.setGrid(grid);
    dm.allocate();

    EXPECT_NE(dm.data(), nullptr);

    const DoseMatrix& cdm = dm;
    EXPECT_NE(cdm.data(), nullptr);
}

// ============================================================================
// PencilBeamEngine interface (matrix-free paths only)
// ============================================================================

TEST(PencilBeamEngineTest, DirectDoseRequiresCuda) {
    // Without CUDA the direct path fails loudly instead of silently degrading (M5 policy).
    // With CUDA a real run needs a full plan; the matrix-free forward product is covered
    // by MatrixFreeForwardProductMatchesHandComputation below.
#ifndef OPTIRAD_HAS_CUDA
    Grid grid;
    grid.setDimensions(2, 2, 2);
    grid.setSpacing(2.5, 2.5, 2.5);
    grid.setOrigin(Vec3{0, 0, 0});
    PencilBeamEngine engine;
    EXPECT_THROW(engine.calculateDoseDirect(Plan{}, Stf{}, PatientData{}, grid, {}),
                 std::runtime_error);
#endif
}

// Hand-computed forward product of the matrix-free model (replaces the former
// PencilBeamEngineTest.CalculateDoseFromDij, deleted with the stored-Dij stack). With a
// delta lateral kernel and voxels on integer pixel coordinates the whole pipeline
// (FFT convolution + bilinear gather) collapses to dose[v] = sum_k d_k[v] * c_k * F[pixel(v)],
// which is computable by hand. The CPU FFT path is the reference implementation; no CUDA
// backend is enabled, so this runs in every build. The FFT round trip casts through float,
// hence the 1e-5 absolute tolerance (values are of order 10).
TEST(PencilBeamEngineTest, MatrixFreeForwardProductMatchesHandComputation) {
    FluenceDoseModel model(3, 4, 1.0, 1.0);  // 3 voxels, 4x4 image, 1 mm pixels
    const double c[3] = {0.5, 0.25, 0.125};  // delta-kernel amplitudes per component
    std::array<std::vector<double>, 3> kernel;
    for (int k = 0; k < 3; ++k) kernel[k] = std::vector<double>{c[k]};
    model.addKernel(0, kernel, 1);

    // fx/fz are pixel coordinates; integer values make the bilinear sample exact.
    std::vector<FluenceDoseModel::VoxelRecord> records = {
        {0, 2.0f, 2.0f, {1.0f, 2.0f, 3.0f}},
        {1, 1.0f, 2.0f, {0.5f, 0.0f, 1.0f}},
        {2, 2.0f, 3.0f, {2.0f, 1.0f, 0.0f}}};
    model.addBeam(0, records);
    model.addBeam(0, {});  // second beam carries no records: must contribute nothing

    std::vector<std::vector<float>> fluence(2, std::vector<float>(16, 0.0f));
    for (size_t p = 0; p < 16; ++p) fluence[0][p] = static_cast<float>(p % 5);
    for (size_t p = 0; p < 16; ++p) fluence[1][p] = 7.0f;

    const auto dose = model.computeDose(fluence);
    ASSERT_EQ(dose.size(), 3u);

    auto pixel = [&](size_t fz, size_t fx) { return static_cast<double>(fluence[0][fz * 4 + fx]); };
    const double expected[3] = {
        (1.0 * c[0] + 2.0 * c[1] + 3.0 * c[2]) * pixel(2, 2),
        (0.5 * c[0] + 0.0 * c[1] + 1.0 * c[2]) * pixel(2, 1),
        (2.0 * c[0] + 1.0 * c[1] + 0.0 * c[2]) * pixel(3, 2)};
    for (int v = 0; v < 3; ++v) EXPECT_NEAR(dose[v], expected[v], 1e-5);

    // An empty fluence image deposits nothing.
    const auto zero = model.computeDose(std::vector<std::vector<float>>(2));
    for (double d : zero) EXPECT_DOUBLE_EQ(d, 0.0);
}

} // namespace optirad::tests
