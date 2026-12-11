#include <gtest/gtest.h>
#include "steering/PhotonIMRTStfGenerator.hpp"
#include "core/Machine.hpp"
#include "core/Stf.hpp"
#include "core/Beam.hpp"
#include "core/Ray.hpp"
#include "geometry/Grid.hpp"
#include "geometry/Structure.hpp"
#include "geometry/StructureSet.hpp"
#include "io/MachineLoader.hpp"
#include <cmath>
#include <memory>
#include <vector>

namespace optirad::tests {

namespace {

/// 8x8x4 grid of 2 mm voxels: 256 voxels, index = r + c*8 + s*64.
Grid makeTestGrid() {
    Grid grid;
    grid.setDimensions(8, 8, 4);
    grid.setSpacing(2.0, 2.0, 2.0);
    grid.setOrigin({0.0, 0.0, 0.0});
    return grid;
}

void addStructure(StructureSet& set, const std::string& name, const std::string& type,
                  std::vector<size_t> voxels) {
    auto structure = std::make_unique<Structure>();
    structure->setName(name);
    structure->setType(type);
    structure->setVoxelIndices(voxels);
    set.addStructure(std::move(structure));
}

/// A 2x2x2 cube in the middle of the grid, far from every border.
std::vector<size_t> centreCube() {
    return {34, 35, 42, 43, 98, 99, 106, 107};
}

/// The whole grid as the patient surface, so the expansion is bounded only by the grid borders.
/// Dilation is constrained to the union of all structure voxels, so a sparse body would stop the
/// margin at the first voxel outside it.
std::vector<size_t> fullBody() {
    std::vector<size_t> body;
    body.reserve(8 * 8 * 4);
    for (size_t s = 0; s < 4; ++s) {
        for (size_t c = 0; c < 8; ++c) {
            for (size_t r = 0; r < 8; ++r) body.push_back(r + c * 8 + s * 64);
        }
    }
    return body;
}

/// Ray target points of a generated STF, in beam then ray order. Two STFs built from the same
/// margin agree exactly, so this pins down what the cache serves. Ray *count* alone is not a
/// usable proxy for margin size: rays are deduplicated on the BEV plane, so a wider bixel
/// (coarser pitch) can produce fewer rays over a larger margin.
std::vector<Vec3> stfTargetPoints(const Stf& stf) {
    std::vector<Vec3> points;
    for (const auto& beam : stf.getBeams()) {
        for (const auto& ray : beam.getRays()) points.push_back(ray.getTargetPoint());
    }
    return points;
}

} // namespace

// ============================================================================
// Run-scoped target margin: precomputed dilation vs the in-generator path
// ============================================================================
//
// Workflows (PlanBuilder -> ArcPipeline) dilate the target margin ONCE per run
// via dilateTargetCoords(), hand the result to each STF generator through
// setTargetVoxelCoords(), and carry it on the Plan. These tests pin the two
// halves of that contract:
//   - a generator fed carried coordinates produces EXACTLY what a generator
//     fed the grid and structure set produces (no behavioural drift), and
//   - the fallback ordering is preserved: both fallbacks (missing inputs, and
//     no voxels in any target structure) are decided before any dilation,
//     because the fallback returns m_targetCoords itself.

class TargetMarginPrecomputeTest : public ::testing::Test {
protected:
    Grid grid = makeTestGrid();
    StructureSet structures;
    Machine machine;

    void SetUp() override {
        machine = MachineLoader::load("photons", "Generic");
        addStructure(structures, "BODY", "EXTERNAL", fullBody());
        addStructure(structures, "PTV", "PTV", centreCube());
    }

    /// Classic path: the generator dilates internally from grid + structures.
    /// The machine is required for the rays to carry real geometry: without it
    /// the beam has no source point and the ray target points are uninitialised.
    PhotonIMRTStfGenerator makeUncachedGenerator(double bixelWidth) const {
        PhotonIMRTStfGenerator gen(0.0, 90.0, 180.0, bixelWidth, {0.0, 0.0, 0.0});
        gen.setMachine(machine);
        gen.setGrid(grid);
        gen.setStructureSet(structures);
        gen.setCTResolution(grid.getSpacing());
        return gen;
    }

    /// Run-scoped path: the generator receives already-dilated margin coordinates
    /// and the explicit precomputed-margin flag, exactly as PlanBuilder and
    /// ArcPipeline::buildControlPointStf set them. The grid and structure set are
    /// deliberately NOT given: the flag makes the generator return the carried
    /// coordinates verbatim, so the two halves of the contract stay comparable.
    PhotonIMRTStfGenerator makeCarriedGenerator(const std::vector<Vec3>& coords,
                                                double bixelWidth) const {
        PhotonIMRTStfGenerator gen(0.0, 90.0, 180.0, bixelWidth, {0.0, 0.0, 0.0});
        gen.setMachine(machine);
        gen.setTargetVoxelCoords(coords);
        gen.setPrecomputedMargin(true);
        gen.setCTResolution(grid.getSpacing());
        return gen;
    }
};

// The static precompute must reproduce, point for point, what the generator's
// internal dilation produces for the same grid, structures and bixel width.
TEST_F(TargetMarginPrecomputeTest, PrecomputedCoordsReproduceUncachedOutputExactly) {
    const auto coords = PhotonIMRTStfGenerator::dilateTargetCoords(grid, structures, 3.0);
    ASSERT_FALSE(coords.empty());

    EXPECT_EQ(stfTargetPoints(makeCarriedGenerator(coords, 3.0).generateStf()),
              stfTargetPoints(makeUncachedGenerator(3.0).generateStf()));
}

// Multi-iteration margins (bixel wider than the voxel spacing) must agree too;
// this exercises the frontier-diff iterations rather than a single expansion.
TEST_F(TargetMarginPrecomputeTest, AgreesForMultiIterationMargin) {
    const auto coords = PhotonIMRTStfGenerator::dilateTargetCoords(grid, structures, 4.0);
    ASSERT_FALSE(coords.empty());

    EXPECT_EQ(stfTargetPoints(makeCarriedGenerator(coords, 4.0).generateStf()),
              stfTargetPoints(makeUncachedGenerator(4.0).generateStf()));
}

// A structure set with no target voxels dilates to an empty margin, and a
// generator carried that empty margin reproduces the uncached no-target
// outcome exactly (both fall back to their own, empty, m_targetCoords).
TEST_F(TargetMarginPrecomputeTest, NoTargetStructuresYieldEmptyMarginIdentically) {
    StructureSet noTarget;
    addStructure(noTarget, "BODY", "EXTERNAL", fullBody());
    addStructure(noTarget, "LUNG", "OAR", centreCube());

    const auto coords = PhotonIMRTStfGenerator::dilateTargetCoords(grid, noTarget, 3.0);
    EXPECT_TRUE(coords.empty());

    PhotonIMRTStfGenerator uncached(0.0, 90.0, 180.0, 3.0, {0.0, 0.0, 0.0});
    uncached.setMachine(machine);
    uncached.setGrid(grid);
    uncached.setStructureSet(noTarget);
    uncached.setCTResolution(grid.getSpacing());

    PhotonIMRTStfGenerator carried(0.0, 90.0, 180.0, 3.0, {0.0, 0.0, 0.0});
    carried.setMachine(machine);
    carried.setTargetVoxelCoords(coords);
    carried.setPrecomputedMargin(true);
    carried.setCTResolution(grid.getSpacing());

    EXPECT_EQ(stfTargetPoints(carried.generateStf()), stfTargetPoints(uncached.generateStf()));
}

// Fallback ordering: with no grid/structure set the generator must return the
// carried coordinates verbatim, never dilate them again and never return empty.
TEST_F(TargetMarginPrecomputeTest, MissingInputsFallBackToCarriedCoordsVerbatim) {
    const std::vector<Vec3> coords{{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}};
    // Single gantry angle (stop == start + step) so the STF holds exactly one beam.
    PhotonIMRTStfGenerator gen(0.0, 90.0, 90.0, 2.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setTargetVoxelCoords(coords);

    const Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 1u);
    // One ray per carried coordinate: the coordinates were used as-is, neither
    // dropped (empty fallback) nor dilated again (which would add neighbours).
    EXPECT_EQ(stf.getBeam(0)->getNumOfRays(), coords.size());
}

// Only target-typed structures contribute to the margin: an OAR must never
// dilate into it.
TEST_F(TargetMarginPrecomputeTest, OnlyTargetTypedStructuresDilate) {
    StructureSet withOar;
    addStructure(withOar, "BODY", "EXTERNAL", fullBody());
    addStructure(withOar, "PTV", "PTV", centreCube());
    addStructure(withOar, "LUNG", "OAR", std::vector<size_t>{0, 1, 8, 9});

    EXPECT_EQ(PhotonIMRTStfGenerator::dilateTargetCoords(grid, withOar, 3.0),
              PhotonIMRTStfGenerator::dilateTargetCoords(grid, structures, 3.0));
}

// The stale-margin scenario: a structure's type changes after the margin was
// computed. The next precompute must reflect the new type; an implementation
// that ignored types or kept a stale value would keep serving the old margin.
TEST_F(TargetMarginPrecomputeTest, TypeChangeIsReflectedOnNextPrecompute) {
    StructureSet ss;
    addStructure(ss, "BODY", "EXTERNAL", fullBody());
    addStructure(ss, "GTV", "GTV", std::vector<size_t>{74, 75});
    addStructure(ss, "PTV", "PTV", centreCube());

    const auto before = PhotonIMRTStfGenerator::dilateTargetCoords(grid, ss, 3.0);
    ASSERT_FALSE(before.empty());

    // Demote the PTV. The GTV is still a target, so the margin must shrink to
    // exactly what a GTV-only structure set produces (never fall back to empty).
    ss.getStructure(2)->setType("OAR");
    const auto after = PhotonIMRTStfGenerator::dilateTargetCoords(grid, ss, 3.0);
    EXPECT_NE(after, before);
    ASSERT_FALSE(after.empty());

    StructureSet gtvOnly;
    addStructure(gtvOnly, "BODY", "EXTERNAL", fullBody());
    addStructure(gtvOnly, "GTV", "GTV", std::vector<size_t>{74, 75});
    EXPECT_EQ(after, PhotonIMRTStfGenerator::dilateTargetCoords(grid, gtvOnly, 3.0));

    // And a generator carried the post-change margin matches the uncached
    // generator over the post-change structure set.
    EXPECT_EQ(stfTargetPoints(makeCarriedGenerator(after, 3.0).generateStf()),
              stfTargetPoints([&] {
                  PhotonIMRTStfGenerator gen(0.0, 90.0, 180.0, 3.0, {0.0, 0.0, 0.0});
                  gen.setMachine(machine);
                  gen.setGrid(grid);
                  gen.setStructureSet(ss);
                  gen.setCTResolution(grid.getSpacing());
                  return gen.generateStf();
              }()));
}

// The mixed state neither PlanBuilder nor ArcPipeline ever constructs, but a mutant that
// ignores the structure TYPE in the pre-scan, or that drops the empty-target fallback, hides
// exactly here: grid and structure set ARE present, no target-typed structure has voxels, and
// carried coordinates are non-empty. The dilation finds nothing, so the empty-target fallback
// fires and returns m_targetCoords — which IS the carried set. That is the legacy behaviour
// this test pins: the fallback is taken (the carried points are used verbatim, exactly once),
// and the OAR is never dilated.
TEST_F(TargetMarginPrecomputeTest, MixedStateNoTargetVoxelsTakesFallbackNotDilation) {
    StructureSet noTarget;
    addStructure(noTarget, "BODY", "EXTERNAL", fullBody());
    addStructure(noTarget, "LUNG", "OAR", centreCube());   // grid+structures present, no target

    const std::vector<Vec3> carried{{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}, {7.0, 8.0, 9.0}};
    // Single gantry angle so the STF holds exactly one beam.
    PhotonIMRTStfGenerator gen(0.0, 90.0, 90.0, 2.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setGrid(grid);
    gen.setStructureSet(noTarget);
    gen.setTargetVoxelCoords(carried);
    gen.setCTResolution(grid.getSpacing());

    const Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 1u);
    // The fallback returned the carried points verbatim: exactly one ray per carried point.
    // A mutant that dilated the OAR (type ignored) would produce far more rays; one that
    // dropped the fallback would produce field-size rays over the whole grid instead.
    EXPECT_EQ(stf.getBeam(0)->getNumOfRays(), carried.size());
}

// The two empty outcomes are distinguishable through the out-parameter, which is what lets
// callers decide a fallback without re-implementing the target predicate (the pre-check that
// used to duplicate it is gone).
TEST_F(TargetMarginPrecomputeTest, DilationResultDistinguishesEmptyCauses) {
    StructureSet noTargetStructures;
    addStructure(noTargetStructures, "BODY", "EXTERNAL", fullBody());
    addStructure(noTargetStructures, "LUNG", "OAR", centreCube());

    StructureSet emptyTarget;
    addStructure(emptyTarget, "BODY", "EXTERNAL", fullBody());
    addStructure(emptyTarget, "PTV", "PTV", {});   // target-typed, zero voxels

    PhotonIMRTStfGenerator::TargetDilation reason{};
    EXPECT_TRUE(PhotonIMRTStfGenerator::dilateTargetCoords(grid, noTargetStructures, 3.0, &reason)
                    .empty());
    EXPECT_EQ(reason, PhotonIMRTStfGenerator::TargetDilation::NoTargetStructures);

    EXPECT_TRUE(PhotonIMRTStfGenerator::dilateTargetCoords(grid, emptyTarget, 3.0, &reason).empty());
    EXPECT_EQ(reason, PhotonIMRTStfGenerator::TargetDilation::TargetStructuresEmpty);

    reason = PhotonIMRTStfGenerator::TargetDilation::NoTargetStructures;
    EXPECT_FALSE(PhotonIMRTStfGenerator::dilateTargetCoords(grid, structures, 3.0, &reason).empty());
    EXPECT_EQ(reason, PhotonIMRTStfGenerator::TargetDilation::Dilated);
}

// The pre-scan must consider EVERY target-typed structure: an empty PTV followed by a voxelled
// GTV still dilates. An implementation that stopped at the first target structure (the old
// pre-check's short-circuit) would report TargetStructuresEmpty and return nothing here.
TEST_F(TargetMarginPrecomputeTest, EmptyTargetStructureDoesNotMaskLaterTarget) {
    StructureSet mixed;
    addStructure(mixed, "BODY", "EXTERNAL", fullBody());
    addStructure(mixed, "PTV", "PTV", {});
    addStructure(mixed, "GTV", "GTV", centreCube());

    PhotonIMRTStfGenerator::TargetDilation reason =
        PhotonIMRTStfGenerator::TargetDilation::TargetStructuresEmpty;
    const auto coords = PhotonIMRTStfGenerator::dilateTargetCoords(grid, mixed, 3.0, &reason);
    EXPECT_EQ(reason, PhotonIMRTStfGenerator::TargetDilation::Dilated);
    EXPECT_EQ(coords, PhotonIMRTStfGenerator::dilateTargetCoords(grid, structures, 3.0));
}

// The explicit flag means "trust m_targetCoords" even when grid and structures are present:
// the carried coordinates are returned verbatim, never re-dilated. This is what lets
// PlanBuilder/ArcPipeline carry a margin without the withholding trick, and it is the only
// state where the flag and the missing-inputs fallback can be told apart.
TEST_F(TargetMarginPrecomputeTest, PrecomputedFlagOverridesGridAndStructures) {
    const std::vector<Vec3> carried{{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}, {7.0, 8.0, 9.0}};
    PhotonIMRTStfGenerator gen(0.0, 90.0, 90.0, 2.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setGrid(grid);            // grid + structures ARE present
    gen.setStructureSet(structures);
    gen.setTargetVoxelCoords(carried);
    gen.setPrecomputedMargin(true);   // ... but the flag says the margin is already dilated

    const Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 1u);
    EXPECT_EQ(stf.getBeam(0)->getNumOfRays(), carried.size());
}

// Flag set but no coordinates supplied: the generator warns and produces field-size rays
// instead of silently emitting an empty target ray set. The warning is the point — the pair
// (flag, coords) is set together by the workflows, and a future caller that sets one without
// the other must not fail silently.
TEST_F(TargetMarginPrecomputeTest, FlagWithoutCoordsWarnsAndFallsBackToFieldSize) {
    PhotonIMRTStfGenerator gen(0.0, 90.0, 90.0, 2.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setPrecomputedMargin(true);   // no setTargetVoxelCoords call

    testing::internal::CaptureStdout();
    const Stf stf = gen.generateStf();
    const auto log = testing::internal::GetCapturedStdout();
    EXPECT_NE(log.find("[WARN]"), std::string::npos) << log;
    // Field-size rays: identical count to a plain no-target generator.
    PhotonIMRTStfGenerator plain(0.0, 90.0, 90.0, 2.0, {0.0, 0.0, 0.0});
    plain.setMachine(machine);
    EXPECT_EQ(stf.getBeam(0)->getNumOfRays(),
              plain.generateStf().getBeam(0)->getNumOfRays());
}

// Pathological mask/grid mismatch: target voxels exist but every index is outside the grid
// (a mask rasterized against a different grid). The dilation counts them as targets yet
// produces no world coordinates. The generator must NOT fall back to carried coordinates
// there — that would aim rays at stale points — and instead reproduce the degenerate-but-
// safe field-size-ray behaviour of the pre-existing code, with a warning.
TEST_F(TargetMarginPrecomputeTest, AllOutOfRangeTargetsDegradeToFieldSizeRays) {
    StructureSet offGrid;
    addStructure(offGrid, "BODY", "EXTERNAL", fullBody());
    addStructure(offGrid, "PTV", "PTV", std::vector<size_t>{1000000, 1000001});  // beyond 256

    PhotonIMRTStfGenerator::TargetDilation reason{};
    const auto coords =
        PhotonIMRTStfGenerator::dilateTargetCoords(grid, offGrid, 3.0, &reason);
    EXPECT_TRUE(coords.empty());
    EXPECT_EQ(reason, PhotonIMRTStfGenerator::TargetDilation::Dilated);

    const std::vector<Vec3> carried{{1.0, 2.0, 3.0}, {4.0, 5.0, 6.0}};
    PhotonIMRTStfGenerator gen(0.0, 90.0, 90.0, 2.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setGrid(grid);
    gen.setStructureSet(offGrid);
    gen.setTargetVoxelCoords(carried);
    gen.setCTResolution(grid.getSpacing());

    testing::internal::CaptureStdout();
    const Stf stf = gen.generateStf();
    const auto log = testing::internal::GetCapturedStdout();
    EXPECT_NE(log.find("[WARN]"), std::string::npos) << log;
    // Field-size rays, NOT two rays at the carried stale points.
    PhotonIMRTStfGenerator plain(0.0, 90.0, 90.0, 2.0, {0.0, 0.0, 0.0});
    plain.setMachine(machine);
    EXPECT_EQ(stf.getBeam(0)->getNumOfRays(),
              plain.generateStf().getBeam(0)->getNumOfRays());
}

// Absolute anchors on an ASYMMETRIC fixture (different extent per axis, non-zero origin,
// an off-centre L-shaped target). The relative tests above compare two code paths and so
// pass symmetrically under mutants that swap the index decomposition, scale the margin
// radius, use the wrong slice divisor or ignore the origin. These numbers were fixed by an
// independent brute-force dilation and match production voxel-for-voxel.
//
// Fixture: dims (10,12,7) — dilation reads index = row + col*10 + slice*80 with dims[0]=rows
// — spacing 2 mm, origin (10,-5,3). BODY = whole grid; PTV = rows 3..5 x cols 4..5 x slices
// 2..3 plus the extra voxel (row 6, col 5, slice 2). Margin per axis = max(spacing, bixel),
// so bixel 1.0/2.0 -> 1 iteration, 3.0/4.0 -> 2, 5.0/6.0 -> 3, 7.0 -> 4.
TEST(TargetMarginAnchorTest, AbsoluteVoxelCountsAndBoundingBox) {
    Grid grid;
    grid.setDimensions(10, 12, 7);
    grid.setSpacing(2.0, 2.0, 2.0);
    grid.setOrigin({10.0, -5.0, 3.0});

    std::vector<size_t> body;
    for (size_t s = 0; s < 7; ++s)
        for (size_t c = 0; c < 12; ++c)
            for (size_t r = 0; r < 10; ++r) body.push_back(r + c * 10 + s * 120);
    std::vector<size_t> ptv;
    for (size_t r = 3; r <= 5; ++r)
        for (size_t c = 4; c <= 5; ++c)
            for (size_t s = 2; s <= 3; ++s) ptv.push_back(r + c * 10 + s * 120);
    ptv.push_back(6 + 5 * 10 + 2 * 120);

    StructureSet ss;
    addStructure(ss, "BODY", "EXTERNAL", body);
    addStructure(ss, "PTV", "PTV", ptv);

    struct Expect {
        double bixel;
        size_t count;
        double minX, maxX, minY, maxY, minZ, maxZ;
    };
    const Expect cases[] = {
        {1.0, 89, 16.0, 22.0, -1.0, 9.0, 5.0, 11.0},
        {3.0, 277, 14.0, 24.0, -3.0, 11.0, 3.0, 13.0},
        {5.0, 546, 12.0, 26.0, -5.0, 13.0, 3.0, 15.0},
        {7.0, 700, 10.0, 28.0, -5.0, 13.0, 3.0, 15.0},
    };
    for (const auto& e : cases) {
        const auto out = PhotonIMRTStfGenerator::dilateTargetCoords(grid, ss, e.bixel);
        ASSERT_EQ(out.size(), e.count) << "bixel " << e.bixel;
        double minX = 1e18, maxX = -1e18, minY = 1e18, maxY = -1e18, minZ = 1e18, maxZ = -1e18;
        for (const auto& p : out) {
            minX = std::min(minX, p[0]); maxX = std::max(maxX, p[0]);
            minY = std::min(minY, p[1]); maxY = std::max(maxY, p[1]);
            minZ = std::min(minZ, p[2]); maxZ = std::max(maxZ, p[2]);
        }
        EXPECT_EQ(minX, e.minX) << "bixel " << e.bixel;
        EXPECT_EQ(maxX, e.maxX) << "bixel " << e.bixel;
        EXPECT_EQ(minY, e.minY) << "bixel " << e.bixel;
        EXPECT_EQ(maxY, e.maxY) << "bixel " << e.bixel;
        EXPECT_EQ(minZ, e.minZ) << "bixel " << e.bixel;
        EXPECT_EQ(maxZ, e.maxZ) << "bixel " << e.bixel;
    }
}

class PhotonIMRTStfGeneratorTest : public ::testing::Test {
protected:
    Machine machine;

    void SetUp() override {
        machine = MachineLoader::load("photons", "Generic");
    }
};

// ============================================================================
// Basic STF generation
// ============================================================================

TEST_F(PhotonIMRTStfGeneratorTest, GenerateStfCreatesCorrectNumberOfBeams) {
    // gantry 0, 40, 80, ..., 320 → 9 beams
    PhotonIMRTStfGenerator gen(0.0, 40.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    EXPECT_EQ(stf.getCount(), 9u);
}

TEST_F(PhotonIMRTStfGeneratorTest, GenerateStfSingleBeam) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    EXPECT_EQ(stf.getCount(), 1u);
}

TEST_F(PhotonIMRTStfGeneratorTest, BeamsHaveCorrectGantryAngles) {
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 4u); // 0, 90, 180, 270

    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getGantryAngle(), 0.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(1)->getGantryAngle(), 90.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(2)->getGantryAngle(), 180.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(3)->getGantryAngle(), 270.0);
}

TEST_F(PhotonIMRTStfGeneratorTest, BeamsHaveZeroCouchAngle) {
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    for (size_t i = 0; i < stf.getCount(); ++i) {
        EXPECT_DOUBLE_EQ(stf.getBeam(i)->getCouchAngle(), 0.0);
    }
}

TEST_F(PhotonIMRTStfGeneratorTest, CollimatorAnglesReachGeneratedBeamsAndProperties) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setGantryAngles({0.0, 90.0});
    gen.setCouchAngles({0.0, 0.0});
    gen.setCollimatorAngles({45.0, 90.0});

    const Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 2u);
    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getCollimatorAngle(), 45.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(1)->getCollimatorAngle(), 90.0);

    const auto properties = gen.generate();
    EXPECT_EQ(properties->collimatorAngles, (std::vector<double>{45.0, 90.0}));
}

// ============================================================================
// Beam properties from machine
// ============================================================================

TEST_F(PhotonIMRTStfGeneratorTest, BeamsHaveCorrectSAD) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getSAD(), 1000.0);
}

TEST_F(PhotonIMRTStfGeneratorTest, BeamsHaveCorrectSCD) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getSCD(), 500.0);
}

TEST_F(PhotonIMRTStfGeneratorTest, BeamsHaveCorrectBixelWidth) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 5.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getBixelWidth(), 5.0);
}

TEST_F(PhotonIMRTStfGeneratorTest, BeamsHaveCorrectIsocenter) {
    Vec3 iso = {-25.7, -289.4, 53.2};
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, iso);
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    const auto& beamIso = stf.getBeam(0)->getIsocenter();
    EXPECT_NEAR(beamIso[0], -25.7, 1e-10);
    EXPECT_NEAR(beamIso[1], -289.4, 1e-10);
    EXPECT_NEAR(beamIso[2], 53.2, 1e-10);
}

TEST_F(PhotonIMRTStfGeneratorTest, BeamsHaveCorrectRadiationMode) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setRadiationMode("photons");

    Stf stf = gen.generateStf();
    EXPECT_EQ(stf.getBeam(0)->getRadiationMode(), "photons");
}

TEST_F(PhotonIMRTStfGeneratorTest, BeamsHaveCorrectMachineName) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    EXPECT_EQ(stf.getBeam(0)->getMachineName(), "Generic");
}

// ============================================================================
// Rays within beams
// ============================================================================

TEST_F(PhotonIMRTStfGeneratorTest, BeamsContainRays) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    EXPECT_GT(stf.getBeam(0)->getNumOfRays(), 0u);
}

TEST_F(PhotonIMRTStfGeneratorTest, RaysHaveCorrectEnergy) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    const auto* beam = stf.getBeam(0);
    for (size_t i = 0; i < beam->getNumOfRays(); ++i) {
        EXPECT_DOUBLE_EQ(beam->getRay(i)->getEnergy(), 6.0);
    }
}

TEST_F(PhotonIMRTStfGeneratorTest, RaysHaveBeamletCorners) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    const auto* beam = stf.getBeam(0);
    ASSERT_GT(beam->getNumOfRays(), 0u);

    // Check that corners are properly computed (not all zeros for non-center rays)
    const auto* ray = beam->getRay(0);
    const auto& corners = ray->getBeamletCornersAtIso();
    // Corners should form a square of bixelWidth side length
    double dx = corners[0][0] - corners[1][0];
    double dz = corners[1][2] - corners[2][2];
    EXPECT_NEAR(std::abs(dx), 7.0, 1e-10); // bixel width
    EXPECT_NEAR(std::abs(dz), 7.0, 1e-10); // bixel width
}

TEST_F(PhotonIMRTStfGeneratorTest, RaysHaveSCDCorners) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    const auto* beam = stf.getBeam(0);
    const auto* ray = beam->getRay(0);

    // SCD corners should be at y = SCD - SAD = -500 (for gantry=0)
    const auto& scdCorners = ray->getRayCornersSCD();
    for (const auto& c : scdCorners) {
        EXPECT_NEAR(c[1], -500.0, 1e-10);
    }

    // SCD corners should be scaled by SCD/SAD = 0.5 relative to iso corners
    const auto& isoCorners = ray->getBeamletCornersAtIso();
    for (int i = 0; i < 4; ++i) {
        EXPECT_NEAR(scdCorners[i][0], isoCorners[i][0] * 0.5, 1e-10);
        EXPECT_NEAR(scdCorners[i][2], isoCorners[i][2] * 0.5, 1e-10);
    }
}

TEST_F(PhotonIMRTStfGeneratorTest, RaysHaveTargetPoints) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    const auto* beam = stf.getBeam(0);
    const auto* ray = beam->getRay(0);

    // Target point BEV should be (2*x, SAD, 2*z) for a ray at (x, 0, z)
    const auto& pos = ray->getRayPosBev();
    const auto& target = ray->getTargetPointBev();
    EXPECT_NEAR(target[0], 2.0 * pos[0], 1e-10);
    EXPECT_NEAR(target[1], 1000.0, 1e-10);
    EXPECT_NEAR(target[2], 2.0 * pos[2], 1e-10);
}

// ============================================================================
// Source point
// ============================================================================

TEST_F(PhotonIMRTStfGeneratorTest, SourcePointBev) {
    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    const auto& sp = stf.getBeam(0)->getSourcePointBev();
    EXPECT_DOUBLE_EQ(sp[0], 0.0);
    EXPECT_DOUBLE_EQ(sp[1], -1000.0);
    EXPECT_DOUBLE_EQ(sp[2], 0.0);
}

// ============================================================================
// Totals across all beams
// ============================================================================

TEST_F(PhotonIMRTStfGeneratorTest, TotalRaysAcrossBeams) {
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    size_t totalRays = stf.getTotalNumOfRays();
    
    // All beams should have the same number of rays (same field size)
    size_t raysPerBeam = stf.getBeam(0)->getNumOfRays();
    EXPECT_EQ(totalRays, raysPerBeam * 4);  // 4 beams
}

TEST_F(PhotonIMRTStfGeneratorTest, TotalBixelsAcrossBeams) {
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    Stf stf = gen.generateStf();
    // For photons: total bixels = total rays (1 bixel per ray)
    EXPECT_EQ(stf.getTotalNumOfBixels(), stf.getTotalNumOfRays());
}

// ============================================================================
// Legacy StfProperties generation still works
// ============================================================================

TEST_F(PhotonIMRTStfGeneratorTest, LegacyGenerateStillWorks) {
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {1.0, 2.0, 3.0});
    auto props = gen.generate();

    ASSERT_NE(props, nullptr);
    EXPECT_EQ(props->numOfBeams, 4u);
    EXPECT_DOUBLE_EQ(props->bixelWidth, 7.0);
    EXPECT_EQ(props->gantryAngles.size(), 4u);
    EXPECT_EQ(props->isoCenters.size(), 4u);
}

// ============================================================================
// Target-aware STF generation
// ============================================================================

TEST_F(PhotonIMRTStfGeneratorTest, TargetAwareGenerationProducesDifferentRayCounts) {
    // Create a target elongated along the x-axis. 
    // At different gantry angles, the projection of this target onto the 
    // BEV isocenter plane will have different extents, producing different ray counts.
    Vec3 iso = {0.0, 0.0, 0.0};

    // Target voxels spread along x: from -35 to +35 mm, narrow in y and z
    std::vector<Vec3> targetCoords;
    for (double x = -35.0; x <= 35.0; x += 7.0) {
        targetCoords.push_back({x, 0.0, 0.0});
    }

    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, iso);
    gen.setMachine(machine);
    gen.setTargetVoxelCoords(targetCoords);

    Stf stf = gen.generateStf();

    ASSERT_EQ(stf.getCount(), 4u); // 0, 90, 180, 270

    // Beams at 0° and 180° see the target spread in BEV-x → more rays
    // Beams at 90° and 270° see the target spread along BEV-y (depth) → fewer rays
    size_t rays0 = stf.getBeam(0)->getNumOfRays();
    size_t rays90 = stf.getBeam(1)->getNumOfRays();
    size_t rays180 = stf.getBeam(2)->getNumOfRays();
    size_t rays270 = stf.getBeam(3)->getNumOfRays();

    // 0° and 180° should have more rays than 90° and 270°
    EXPECT_GT(rays0, rays90);
    EXPECT_GT(rays180, rays270);

    // The ray counts should NOT all be identical
    bool allSame = (rays0 == rays90) && (rays90 == rays180) && (rays180 == rays270);
    EXPECT_FALSE(allSame);
}

TEST_F(PhotonIMRTStfGeneratorTest, TargetAwareBeamsStillHaveCorners) {
    Vec3 iso = {0.0, 0.0, 0.0};
    std::vector<Vec3> targetCoords;
    for (double x = -14.0; x <= 14.0; x += 7.0) {
        for (double z = -14.0; z <= 14.0; z += 7.0) {
            targetCoords.push_back({x, 0.0, z});
        }
    }

    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 7.0, iso);
    gen.setMachine(machine);
    gen.setTargetVoxelCoords(targetCoords);

    Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 1u);

    const auto* beam = stf.getBeam(0);
    ASSERT_GT(beam->getNumOfRays(), 0u);

    // Every ray should have well-formed corners
    for (size_t i = 0; i < beam->getNumOfRays(); ++i) {
        const auto* ray = beam->getRay(i);
        ASSERT_NE(ray, nullptr);
        const auto& corners = ray->getBeamletCornersAtIso();
        // The corners of each beamlet should span bixelWidth in x and z
        double dx = corners[0][0] - corners[1][0]; // (+x) - (-x) = bixelWidth
        double dz = corners[1][2] - corners[2][2]; // (+z) - (-z) = bixelWidth
        EXPECT_NEAR(std::abs(dx), 7.0, 1e-10);
        EXPECT_NEAR(std::abs(dz), 7.0, 1e-10);
    }
}

TEST_F(PhotonIMRTStfGeneratorTest, TargetAwareWithCTResolution) {
    Vec3 iso = {0.0, 0.0, 0.0};
    std::vector<Vec3> targetCoords = {{0.0, 0.0, 0.0}};

    PhotonIMRTStfGenerator gen(0.0, 360.0, 360.0, 3.0, iso);
    gen.setMachine(machine);
    gen.setTargetVoxelCoords(targetCoords);
    gen.setCTResolution({7.0, 7.0, 7.0});

    Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 1u);

    // With bixelWidth=3, no Grid/StructureSet → no 3D dilation, single voxel produces 1 ray.
    // Then ctRes padding: 3 < 7, pad = floor(7/3) = 2 → 5x5 = 25 rays
    EXPECT_EQ(stf.getBeam(0)->getNumOfRays(), 25u);
}

TEST_F(PhotonIMRTStfGeneratorTest, FallbackToGridWhenNoTargetCoords) {
    // When no target voxel coords are set, should fall back to grid-based generation
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    // Don't call setTargetVoxelCoords

    Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 4u);

    // All beams should have the same ray count (grid-based, same field size)
    size_t rays0 = stf.getBeam(0)->getNumOfRays();
    for (size_t i = 1; i < stf.getCount(); ++i) {
        EXPECT_EQ(stf.getBeam(i)->getNumOfRays(), rays0);
    }
}

// ============================================================================
// Couch angle support
// ============================================================================

TEST_F(PhotonIMRTStfGeneratorTest, CouchStartStepStop) {
    // 4 gantry angles: 0, 90, 180, 270
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    // 2 couch angles: 0, 15 → Cartesian product: 4 gantry × 2 couch = 8 beams
    gen.setCouchAngles(0.0, 15.0, 30.0);

    Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 8u);

    // Arc 1 (couch=0): gantry 0, 90, 180, 270
    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getGantryAngle(), 0.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getCouchAngle(), 0.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(1)->getGantryAngle(), 90.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(1)->getCouchAngle(), 0.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(2)->getGantryAngle(), 180.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(2)->getCouchAngle(), 0.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(3)->getGantryAngle(), 270.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(3)->getCouchAngle(), 0.0);

    // Arc 2 (couch=15): gantry 0, 90, 180, 270
    EXPECT_DOUBLE_EQ(stf.getBeam(4)->getGantryAngle(), 0.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(4)->getCouchAngle(), 15.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(5)->getGantryAngle(), 90.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(5)->getCouchAngle(), 15.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(6)->getGantryAngle(), 180.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(6)->getCouchAngle(), 15.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(7)->getGantryAngle(), 270.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(7)->getCouchAngle(), 15.0);
}

TEST_F(PhotonIMRTStfGeneratorTest, CouchStartStepStopProps) {
    // Also verify the generate() path (StfProperties) does Cartesian product
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setCouchAngles(0.0, 10.0, 30.0);  // 3 couch: 0, 10, 20 → 4×3 = 12 beams

    auto props = gen.generate();
    ASSERT_EQ(props->numOfBeams, 12u);
    ASSERT_EQ(props->gantryAngles.size(), 12u);
    ASSERT_EQ(props->couchAngles.size(), 12u);
    EXPECT_TRUE(props->isValid());

    // First arc: gantry=[0,90,180,270] couch=0
    for (size_t i = 0; i < 4; ++i) {
        EXPECT_DOUBLE_EQ(props->couchAngles[i], 0.0);
    }
    // Second arc: gantry=[0,90,180,270] couch=10
    for (size_t i = 4; i < 8; ++i) {
        EXPECT_DOUBLE_EQ(props->couchAngles[i], 10.0);
    }
    // Third arc: gantry=[0,90,180,270] couch=20
    for (size_t i = 8; i < 12; ++i) {
        EXPECT_DOUBLE_EQ(props->couchAngles[i], 20.0);
    }
}

TEST_F(PhotonIMRTStfGeneratorTest, CouchAnglesPairedWithGantry) {
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    // Explicit couch angle list (must be same length as gantry)
    gen.setCouchAngles({10.0, 20.0, 30.0, 40.0});

    Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 4u);

    // Verify paired: beam[i] = (gantry[i], couch[i])
    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getGantryAngle(), 0.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getCouchAngle(), 10.0);

    EXPECT_DOUBLE_EQ(stf.getBeam(1)->getGantryAngle(), 90.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(1)->getCouchAngle(), 20.0);

    EXPECT_DOUBLE_EQ(stf.getBeam(2)->getGantryAngle(), 180.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(2)->getCouchAngle(), 30.0);

    EXPECT_DOUBLE_EQ(stf.getBeam(3)->getGantryAngle(), 270.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(3)->getCouchAngle(), 40.0);
}

TEST_F(PhotonIMRTStfGeneratorTest, UniformCouchAngle) {
    // When couch step=0, all beams get the same couch angle
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    // Single couch angle = 25.0 for all beams
    gen.setCouchAngles(25.0, 0.0, 0.0);

    Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 4u);

    for (size_t i = 0; i < stf.getCount(); ++i) {
        EXPECT_DOUBLE_EQ(stf.getBeam(i)->getCouchAngle(), 25.0);
    }
}

TEST_F(PhotonIMRTStfGeneratorTest, GeneratePropsWithCouchAngles) {
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);
    gen.setCouchAngles({5.0, 10.0, 15.0, 20.0});

    auto props = gen.generate();
    ASSERT_EQ(props->gantryAngles.size(), 4u);
    ASSERT_EQ(props->couchAngles.size(), 4u);

    EXPECT_DOUBLE_EQ(props->couchAngles[0], 5.0);
    EXPECT_DOUBLE_EQ(props->couchAngles[1], 10.0);
    EXPECT_DOUBLE_EQ(props->couchAngles[2], 15.0);
    EXPECT_DOUBLE_EQ(props->couchAngles[3], 20.0);
    EXPECT_TRUE(props->isValid());
}

TEST_F(PhotonIMRTStfGeneratorTest, CouchAnglesResizedToMatchGantry) {
    // If couch list is shorter, it gets padded with last value
    PhotonIMRTStfGenerator gen(0.0, 90.0, 360.0, 7.0, {0.0, 0.0, 0.0});
    gen.setMachine(machine);

    // Only 2 couch angles for 4 gantry angles
    gen.setCouchAngles({10.0, 20.0});

    Stf stf = gen.generateStf();
    ASSERT_EQ(stf.getCount(), 4u);

    EXPECT_DOUBLE_EQ(stf.getBeam(0)->getCouchAngle(), 10.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(1)->getCouchAngle(), 20.0);
    // Padded with last value (20.0)
    EXPECT_DOUBLE_EQ(stf.getBeam(2)->getCouchAngle(), 20.0);
    EXPECT_DOUBLE_EQ(stf.getBeam(3)->getCouchAngle(), 20.0);
}

} // namespace optirad::tests

int main(int argc, char** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
