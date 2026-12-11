#include <gtest/gtest.h>
#include "geometry/VoxelDilation.hpp"
#include <set>
#include <algorithm>
#include <random>
#include <limits>
#include <vector>

namespace optirad::tests {

// Reference implementation: the original std::set-based algorithm, kept verbatim
// so the flat-grid / frontier-diff production version can be checked against it
// for exact set equality. Do not "optimise" this - it is the oracle.
std::vector<size_t> dilateVoxelsReference(
    const std::vector<size_t>& targetVoxelIndices,
    const std::set<size_t>& allVoxelIndices,
    const std::array<size_t, 3>& dimensions,
    const std::array<double, 3>& spacing,
    const std::array<double, 3>& margin)
{
    size_t ny = dimensions[0];
    size_t nx = dimensions[1];
    size_t nz = dimensions[2];

    int voxelMarginY = static_cast<int>(std::round(margin[0] / spacing[0]));
    int voxelMarginX = static_cast<int>(std::round(margin[1] / spacing[1]));
    int voxelMarginZ = static_cast<int>(std::round(margin[2] / spacing[2]));
    int maxIter = std::max({voxelMarginY, voxelMarginX, voxelMarginZ});

    if (maxIter <= 0) {
        return targetVoxelIndices;
    }

    std::set<size_t> enlarged(targetVoxelIndices.begin(), targetVoxelIndices.end());

    for (int cnt = 1; cnt <= maxIter; ++cnt) {
        std::vector<size_t> frontier(enlarged.begin(), enlarged.end());

        struct Sub { size_t row; size_t col; size_t slice; };
        std::vector<Sub> subs;
        subs.reserve(frontier.size());

        for (size_t idx : frontier) {
            size_t row   = idx % ny;
            size_t col   = (idx / ny) % nx;
            size_t slice = idx / (ny * nx);

            if (row == 0 || row == ny - 1 ||
                col == 0 || col == nx - 1 ||
                slice == 0 || slice == nz - 1) {
                continue;
            }
            subs.push_back({row, col, slice});
        }

        int dy = (voxelMarginY >= cnt) ? 1 : 0;
        int dx = (voxelMarginX >= cnt) ? 1 : 0;
        int dz = (voxelMarginZ >= cnt) ? 1 : 0;

        for (int di = -1; di <= 1; ++di) {
            for (int dj = -1; dj <= 1; ++dj) {
                for (int dk = -1; dk <= 1; ++dk) {
                    if (di == 0 && dj == 0 && dk == 0) continue;

                    for (const auto& s : subs) {
                        size_t newRow   = s.row   + di * dy;
                        size_t newCol   = s.col   + dj * dx;
                        size_t newSlice = s.slice + dk * dz;

                        size_t newIdx = newRow + newCol * ny + newSlice * ny * nx;

                        if (allVoxelIndices.count(newIdx)) {
                            enlarged.insert(newIdx);
                        }
                    }
                }
            }
        }
    }

    return std::vector<size_t>(enlarged.begin(), enlarged.end());
}

// Runs both implementations on the same input and asserts byte-for-byte equal
// output (same elements, same ascending order, same multiplicity).
void ExpectSameAsReference(const std::vector<size_t>& target,
                           const std::set<size_t>& all,
                           const std::array<size_t, 3>& dims,
                           const std::array<double, 3>& spacing,
                           const std::array<double, 3>& margin)
{
    const auto got = dilateVoxels(target, all, dims, spacing, margin);
    const auto want = dilateVoxelsReference(target, all, dims, spacing, margin);

    EXPECT_EQ(got.size(), want.size());
    EXPECT_TRUE(std::is_sorted(got.begin(), got.end()));
    EXPECT_TRUE(std::equal(got.begin(), got.end(), want.begin(), want.end()));
    EXPECT_EQ(std::adjacent_find(got.begin(), got.end()), got.end());
}

class VoxelDilationTest : public ::testing::Test {
protected:
    // Helper: convert (row, col, slice) to 1-based linear index
    // Column-major: idx1 = row + col*ny + slice*ny*nx + 1
    size_t sub2ind(size_t row, size_t col, size_t slice, size_t ny, size_t nx) const {
        return row + col * ny + slice * ny * nx + 1;
    }

    // Helper: convert 1-based linear index to subscripts
    void ind2sub(size_t idx1, size_t ny, size_t nx, size_t& row, size_t& col, size_t& slice) const {
        size_t idx0 = idx1 - 1;
        row   = idx0 % ny;
        col   = (idx0 / ny) % nx;
        slice = idx0 / (ny * nx);
    }
};

TEST_F(VoxelDilationTest, NoMarginReturnsOriginal) {
    std::array<size_t, 3> dims = {10, 10, 10};
    std::array<double, 3> spacing = {1.0, 1.0, 1.0};
    std::array<double, 3> margin = {0.0, 0.0, 0.0};

    std::vector<size_t> target = {sub2ind(5, 5, 5, 10, 10)};
    std::set<size_t> allVoxels;
    for (size_t i = 1; i <= 1000; ++i) allVoxels.insert(i);

    auto result = dilateVoxels(target, allVoxels, dims, spacing, margin);
    EXPECT_EQ(result.size(), 1u);
    EXPECT_EQ(result[0], target[0]);
}

TEST_F(VoxelDilationTest, SingleVoxelDilatedBy1) {
    // 10x10x10 grid, single voxel at center (5,5,5), margin=1mm, spacing=1mm
    // Should expand to 3x3x3 = 27 voxels (26-connectivity, 1 iteration)
    std::array<size_t, 3> dims = {10, 10, 10};
    std::array<double, 3> spacing = {1.0, 1.0, 1.0};
    std::array<double, 3> margin = {1.0, 1.0, 1.0};

    std::vector<size_t> target = {sub2ind(5, 5, 5, 10, 10)};
    std::set<size_t> allVoxels;
    for (size_t i = 1; i <= 1000; ++i) allVoxels.insert(i);

    auto result = dilateVoxels(target, allVoxels, dims, spacing, margin);

    // 26-connectivity dilation of a single voxel by 1 step: 3x3x3 = 27
    EXPECT_EQ(result.size(), 27u);
}

TEST_F(VoxelDilationTest, ConstrainedToPatientSurface) {
    // Only include a subset of voxels as "patient surface"
    // Dilation should not extend beyond patient surface
    std::array<size_t, 3> dims = {10, 10, 10};
    std::array<double, 3> spacing = {1.0, 1.0, 1.0};
    std::array<double, 3> margin = {1.0, 1.0, 1.0};

    std::vector<size_t> target = {sub2ind(5, 5, 5, 10, 10)};

    // Only add a few neighbors as patient surface
    std::set<size_t> allVoxels;
    allVoxels.insert(sub2ind(5, 5, 5, 10, 10)); // center
    allVoxels.insert(sub2ind(6, 5, 5, 10, 10)); // +row
    allVoxels.insert(sub2ind(4, 5, 5, 10, 10)); // -row
    allVoxels.insert(sub2ind(5, 6, 5, 10, 10)); // +col

    auto result = dilateVoxels(target, allVoxels, dims, spacing, margin);

    // Should only include voxels that are in allVoxels
    std::set<size_t> resultSet(result.begin(), result.end());
    for (size_t idx : resultSet) {
        EXPECT_TRUE(allVoxels.count(idx) > 0);
    }
    // Should have at most 4 voxels
    EXPECT_LE(result.size(), 4u);
}

TEST_F(VoxelDilationTest, BorderVoxelsNotExpanded) {
    // Voxel at the border of the grid should not cause out-of-bounds
    std::array<size_t, 3> dims = {10, 10, 10};
    std::array<double, 3> spacing = {1.0, 1.0, 1.0};
    std::array<double, 3> margin = {1.0, 1.0, 1.0};

    // Voxel at corner (0, 0, 0)
    std::vector<size_t> target = {sub2ind(0, 0, 0, 10, 10)};
    std::set<size_t> allVoxels;
    for (size_t i = 1; i <= 1000; ++i) allVoxels.insert(i);

    auto result = dilateVoxels(target, allVoxels, dims, spacing, margin);

    // Border voxels are excluded from expansion, so only the original voxel
    EXPECT_GE(result.size(), 1u);
}

TEST_F(VoxelDilationTest, AnisotropicMargin) {
    // Different margin per axis: margin_y=2, margin_x=1, margin_z=0
    // voxelMargins = round({2/1, 1/1, 0/1}) = {2, 1, 0}
    // maxIter = 2
    std::array<size_t, 3> dims = {20, 20, 20};
    std::array<double, 3> spacing = {1.0, 1.0, 1.0};
    std::array<double, 3> margin = {2.0, 1.0, 0.0};

    std::vector<size_t> target = {sub2ind(10, 10, 10, 20, 20)};
    std::set<size_t> allVoxels;
    for (size_t i = 1; i <= 8000; ++i) allVoxels.insert(i);

    auto result = dilateVoxels(target, allVoxels, dims, spacing, margin);

    // The expansion should be asymmetric
    // Row (y): ±2, Col (x): ±1, Slice (z): 0
    std::set<size_t> resultSet(result.begin(), result.end());

    // Check center is included
    EXPECT_TRUE(resultSet.count(sub2ind(10, 10, 10, 20, 20)));

    // Check row expansion: (12, 10, 10) should be included (2 steps in row)
    EXPECT_TRUE(resultSet.count(sub2ind(12, 10, 10, 20, 20)));

    // Check col expansion: (10, 11, 10) should be included (1 step in col)
    EXPECT_TRUE(resultSet.count(sub2ind(10, 11, 10, 20, 20)));

    // Check no slice expansion: (10, 10, 11) should NOT be included
    EXPECT_FALSE(resultSet.count(sub2ind(10, 10, 11, 20, 20)));
}

TEST_F(VoxelDilationTest, MultipleIterationsExpand) {
    // Margin = 2mm, spacing = 1mm → voxelMargins = {2,2,2}, maxIter = 2
    // Single voxel should expand to 5x5x5 = 125
    std::array<size_t, 3> dims = {20, 20, 20};
    std::array<double, 3> spacing = {1.0, 1.0, 1.0};
    std::array<double, 3> margin = {2.0, 2.0, 2.0};

    std::vector<size_t> target = {sub2ind(10, 10, 10, 20, 20)};
    std::set<size_t> allVoxels;
    for (size_t i = 1; i <= 8000; ++i) allVoxels.insert(i);

    auto result = dilateVoxels(target, allVoxels, dims, spacing, margin);

    // 26-connectivity dilation by 2: in each iteration, each active voxel
    // expands to its 26 neighbors. After 2 iterations from a single voxel,
    // the result is a 5x5x5 cube = 125 voxels
    EXPECT_EQ(result.size(), 125u);
}

TEST_F(VoxelDilationTest, NonUniformSpacingCorrectVoxelMargins) {
    // margin = {7, 7, 7} mm, spacing = {0.976, 0.976, 2.0} mm
    // voxelMargins = round({7/0.976, 7/0.976, 7/2.0}) = round({7.17, 7.17, 3.5}) = {7, 7, 4}
    // This mimics the JOHN_DOE_LUNG case
    std::array<size_t, 3> dims = {20, 20, 20};
    std::array<double, 3> spacing = {0.976562, 0.976562, 2.0};
    std::array<double, 3> margin = {7.0, 7.0, 7.0};

    std::vector<size_t> target = {sub2ind(10, 10, 10, 20, 20)};
    std::set<size_t> allVoxels;
    for (size_t i = 1; i <= 8000; ++i) allVoxels.insert(i);

    auto result = dilateVoxels(target, allVoxels, dims, spacing, margin);

    // voxelMargins = {7, 7, 4}, maxIter = 7
    // Result should be (2*7+1) × (2*7+1) × (2*4+1) = 15 × 15 × 9 = 2025 voxels
    // but limited by grid boundaries (center at 10, grid 0-19)
    // In row: 10±7 = 3..17 → 15 voxels (fits)
    // In col: 10±7 = 3..17 → 15 voxels (fits)
    // In slice: 10±4 = 6..14 → 9 voxels (fits)
    // So 15 * 15 * 9 = 2025
    EXPECT_EQ(result.size(), 2025u);
}

// ===========================================================================
// Equivalence against the original std::set-based algorithm
// ===========================================================================

// Builds a solid box of indices in [r0,r1] x [c0,c1] x [s0,s1] (0-based subscripts).
std::vector<size_t> makeBox(size_t r0, size_t r1, size_t c0, size_t c1,
                            size_t s0, size_t s1, size_t ny, size_t nx)
{
    std::vector<size_t> out;
    for (size_t slice = s0; slice <= s1; ++slice)
        for (size_t col = c0; col <= c1; ++col)
            for (size_t row = r0; row <= r1; ++row)
                out.push_back(row + col * ny + slice * ny * nx);
    return out;
}

std::set<size_t> fullGrid(size_t ny, size_t nx, size_t nz)
{
    std::set<size_t> all;
    for (size_t i = 0; i < ny * nx * nz; ++i) all.insert(i);
    return all;
}

TEST_F(VoxelDilationTest, MatchesReferenceEmptyTarget) {
    std::array<size_t, 3> dims = {9, 8, 7};
    auto all = fullGrid(9, 8, 7);
    ExpectSameAsReference({}, all, dims, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0});
}

TEST_F(VoxelDilationTest, MatchesReferenceSingleVoxel) {
    std::array<size_t, 3> dims = {11, 12, 13};
    auto all = fullGrid(11, 12, 13);
    ExpectSameAsReference(makeBox(5, 5, 6, 6, 7, 7, 11, 12), all, dims,
                          {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0});
}

TEST_F(VoxelDilationTest, MatchesReferenceSolidCubeMultiIteration) {
    // cnt > 1 exercised: 3 mm margin at 1 mm spacing -> 3 iterations.
    std::array<size_t, 3> dims = {16, 16, 16};
    auto all = fullGrid(16, 16, 16);
    ExpectSameAsReference(makeBox(6, 9, 6, 9, 6, 9, 16, 16), all, dims,
                          {1.0, 1.0, 1.0}, {3.0, 3.0, 3.0});
}

TEST_F(VoxelDilationTest, MatchesReferenceAnisotropicMultiIteration) {
    // Unequal per-axis margins: iterations where only some axes are active.
    std::array<size_t, 3> dims = {14, 15, 16};
    auto all = fullGrid(14, 15, 16);
    ExpectSameAsReference(makeBox(5, 7, 6, 8, 7, 9, 14, 15), all, dims,
                          {1.0, 1.0, 1.0}, {4.0, 2.0, 0.0});
}

TEST_F(VoxelDilationTest, MatchesReferenceTargetTouchingBorder) {
    // The margin would run off the grid edge on three sides: border voxels are
    // skipped, so the result is clipped.
    std::array<size_t, 3> dims = {10, 10, 10};
    auto all = fullGrid(10, 10, 10);
    ExpectSameAsReference(makeBox(0, 2, 0, 2, 0, 2, 10, 10), all, dims,
                          {1.0, 1.0, 1.0}, {3.0, 3.0, 3.0});
}

TEST_F(VoxelDilationTest, MatchesReferenceTargetOnEveryBorder) {
    // Corner, edge and face voxels at once, plus a patient surface that does not
    // cover the whole grid so clipping and surface constraints interact.
    std::array<size_t, 3> dims = {9, 9, 9};
    std::set<size_t> all;
    for (size_t s = 0; s < 9; ++s)
        for (size_t c = 0; c < 9; ++c)
            for (size_t r = 0; r < 9; ++r)
                if ((r + c + s) % 7 != 3) all.insert(r + c * 9 + s * 81);

    std::vector<size_t> target = makeBox(0, 0, 0, 8, 0, 8, 9, 9);
    auto t2 = makeBox(8, 8, 8, 8, 0, 8, 9, 9);
    target.insert(target.end(), t2.begin(), t2.end());
    auto t3 = makeBox(0, 8, 4, 4, 4, 4, 9, 9);
    target.insert(target.end(), t3.begin(), t3.end());

    ExpectSameAsReference(target, all, dims, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0});
}

TEST_F(VoxelDilationTest, MatchesReferenceInternalCavity) {
    // Shell with a hollow core: the cavity must stay hollow where the surface
    // blocks it, and fill where it does not.
    std::array<size_t, 3> dims = {13, 13, 13};
    auto all = fullGrid(13, 13, 13);

    std::vector<size_t> target = makeBox(3, 9, 3, 9, 3, 9, 13, 13);
    std::set<size_t> targetSet(target.begin(), target.end());
    for (size_t idx : makeBox(5, 7, 5, 7, 5, 7, 13, 13)) targetSet.erase(idx);
    std::vector<size_t> hollow(targetSet.begin(), targetSet.end());

    ExpectSameAsReference(hollow, all, dims, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0});

    // Same shape but the surface excludes the cavity, so it cannot be filled.
    std::set<size_t> blockedSurface = all;
    for (size_t idx : makeBox(5, 7, 5, 7, 5, 7, 13, 13)) blockedSurface.erase(idx);
    ExpectSameAsReference(hollow, blockedSurface, dims, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0});
}

TEST_F(VoxelDilationTest, MatchesReferenceSparseRandomSet) {
    // Randomised sparse target and a random patient surface, over several seeds.
    std::mt19937_64 rng(20261210);
    const size_t ny = 17, nx = 18, nz = 19;
    const size_t total = ny * nx * nz;
    std::array<size_t, 3> dims = {ny, nx, nz};

    for (int trial = 0; trial < 5; ++trial) {
        std::uniform_real_distribution<double> u(0.0, 1.0);
        std::set<size_t> all;
        for (size_t i = 0; i < total; ++i) {
            if (u(rng) < 0.72) all.insert(i);
        }
        std::vector<size_t> target;
        for (size_t i = 0; i < total; ++i) {
            if (u(rng) < 0.04 && all.count(i)) target.push_back(i);
        }
        // Duplicate target entries: the reference dedupes via std::set.
        if (!target.empty()) {
            target.push_back(target.front());
            target.push_back(target[target.size() / 2]);
        }
        ASSERT_FALSE(target.empty());

        const double m = trial < 3 ? 2.0 : 3.0;
        ExpectSameAsReference(target, all, dims, {1.0, 1.0, 1.0}, {m, m, m});
    }
}

TEST_F(VoxelDilationTest, MatchesReferenceNonUniformSpacing) {
    // The JOHN_DOE_LUNG-style case: margin/spacing rounding gives {7,7,4} steps,
    // so iterations 5..7 only expand in-plane.
    std::array<size_t, 3> dims = {20, 20, 20};
    auto all = fullGrid(20, 20, 20);
    ExpectSameAsReference(makeBox(9, 11, 9, 11, 9, 11, 20, 20), all, dims,
                          {0.976562, 0.976562, 2.0}, {7.0, 7.0, 7.0});
}

TEST_F(VoxelDilationTest, MatchesReferenceTargetOutsidePatientSurface) {
    // Target voxels that are not part of the surface still belong to the result.
    std::array<size_t, 3> dims = {11, 11, 11};
    std::set<size_t> all = fullGrid(11, 11, 11);
    for (size_t idx : makeBox(4, 6, 4, 6, 4, 6, 11, 11)) all.erase(idx);  // target region removed

    ExpectSameAsReference(makeBox(5, 5, 5, 5, 5, 5, 11, 11), all, dims,
                          {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0});
    ExpectSameAsReference(makeBox(4, 6, 4, 6, 4, 6, 11, 11), all, dims,
                          {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0});
}

// ===========================================================================
// Out-of-range input indices
// ===========================================================================
//
// The production grid is sized from the inputs, so an index at or beyond
// ny*nx*nz is the one input class the flat grid cannot absorb by sizing alone:
// its subscripts can pass the border test (index 1055 on a 10x10x10 grid has
// slice 10, neither 0 nor 9) and its neighbours then fall outside the
// allocation. The old std::set version was read-only and merely produced bogus
// extra voxels; the new one must produce no writes outside the grid at all.
// These tests are the regression guard for that.

TEST_F(VoxelDilationTest, OutOfRangeTargetIndexIsKeptButNotExpanded) {
    std::array<size_t, 3> dims = {10, 10, 10};
    auto all = fullGrid(10, 10, 10);

    // 1055 -> (r5, c5, s10): passes the subscript border test, is off the grid.
    const size_t oor = 1055;
    ASSERT_GE(oor, 10u * 10u * 10u);

    const auto got = dilateVoxels({oor}, all, dims, {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0});

    // In the result, and nothing was generated from it.
    ASSERT_EQ(got.size(), 1u);
    EXPECT_EQ(got[0], oor);
}

TEST_F(VoxelDilationTest, OutOfRangeIndicesDoNotCorruptOrDiverge) {
    // Mixed in-range and out-of-range targets, several shapes, checked against
    // the reference for the in-range part only (the reference expands the
    // out-of-range voxels and invents neighbours - behaviour deliberately not
    // reproduced by the production version).
    std::array<size_t, 3> dims = {10, 10, 10};
    auto all = fullGrid(10, 10, 10);
    const size_t n3 = 10u * 10u * 10u;

    const std::vector<std::vector<size_t>> cases = {
        {1055},                                     // slice 10, interior-looking
        {1144},                                     // another interior-looking OOR
        {5055},                                     // far past the end
        {n3},                                       // exactly one past the end
        {n3 - 1},                                   // exactly the last in-range index
        {std::numeric_limits<size_t>::max()},       // sizing overflow bait
        {sub2ind(5, 5, 5, 10, 10), 1055},           // mixed
        {1055, 1055, 1144},                         // duplicated OOR
        {std::numeric_limits<size_t>::max(), 1055, sub2ind(5, 5, 5, 10, 10)},
    };

    for (const auto& target : cases) {
        std::vector<size_t> inRange;
        for (size_t idx : target) {
            if (idx < n3) inRange.push_back(idx);
        }

        const auto got = dilateVoxels(target, all, dims, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0});

        // Every out-of-range target index survives...
        for (size_t idx : target) {
            if (idx >= n3) EXPECT_NE(std::find(got.begin(), got.end(), idx), got.end())
                                                   << "index " << idx << " was dropped";
        }
        // ...and the in-range part is exactly what the reference produces for
        // the in-range targets alone (no bogus neighbours from the OOR voxels).
        const auto want = dilateVoxelsReference(inRange, all, dims, {1.0, 1.0, 1.0}, {2.0, 2.0, 2.0});
        std::vector<size_t> gotInRange;
        for (size_t idx : got) {
            if (idx < n3) gotInRange.push_back(idx);
        }
        EXPECT_EQ(gotInRange, want) << "target size " << target.size();

        EXPECT_TRUE(std::is_sorted(got.begin(), got.end()));
        EXPECT_EQ(std::adjacent_find(got.begin(), got.end()), got.end());
    }
}

TEST_F(VoxelDilationTest, OutOfRangeSurfaceIndicesAreInert) {
    // Out-of-range entries in allVoxelIndices must not create result voxels.
    std::array<size_t, 3> dims = {10, 10, 10};
    std::set<size_t> all = fullGrid(10, 10, 10);
    const size_t n3 = 10u * 10u * 10u;
    all.insert(n3 + 7);
    all.insert(std::numeric_limits<size_t>::max());

    const auto got = dilateVoxels(makeBox(5, 5, 5, 5, 5, 5, 10, 10), all, dims,
                                  {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0});

    EXPECT_EQ(std::find(got.begin(), got.end(), n3 + 7), got.end());
    EXPECT_EQ(std::find(got.begin(), got.end(), std::numeric_limits<size_t>::max()), got.end());
    EXPECT_EQ(got.size(), 27u);  // unaffected by the bogus surface entries
}

TEST_F(VoxelDilationTest, OutOfRangeTargetWithSparseSurfaceStaysInBounds) {
    // The dangerous combination: an interior-looking OOR target and a surface
    // that covers the whole *allocated* index space, so any off-by-N write lands
    // on a kAvailable slot and gets claimed. Under ASan this is the case that
    // used to report a heap-buffer-overflow WRITE.
    std::array<size_t, 3> dims = {10, 10, 10};
    std::set<size_t> all;
    for (size_t i = 0; i < 10u * 10u * 10u + 64; ++i) all.insert(i);  // extends past the grid

    const auto got = dilateVoxels({1055}, all, dims, {1.0, 1.0, 1.0}, {1.0, 1.0, 1.0});
    EXPECT_EQ(got, std::vector<size_t>{1055});
}

TEST_F(VoxelDilationTest, ResultIsSortedUniqueAndStableAcrossThreadCounts) {
    // The parallel claim order must not leak into the output: the result has to
    // be identical to the reference for every thread count, including 1.
    std::array<size_t, 3> dims = {15, 15, 15};
    auto all = fullGrid(15, 15, 15);
    const auto target = makeBox(5, 9, 5, 9, 5, 9, 15, 15);
    const auto want = dilateVoxelsReference(target, all, dims, {1.0, 1.0, 1.0}, {3.0, 3.0, 3.0});

    std::vector<int> threadCounts = {1};
#ifdef _OPENMP
    const int maxThreads = omp_get_max_threads();
    for (int t = 2; t <= maxThreads; t *= 2) threadCounts.push_back(t);
    if (threadCounts.back() != maxThreads) threadCounts.push_back(maxThreads);
#endif

    for (int t : threadCounts) {
#ifdef _OPENMP
        omp_set_num_threads(t);
#endif
        for (int run = 0; run < 3; ++run) {
            const auto got = dilateVoxels(target, all, dims, {1.0, 1.0, 1.0}, {3.0, 3.0, 3.0});
            EXPECT_EQ(got, want) << "thread count " << t << ", run " << run;
        }
    }

    const auto last = dilateVoxels(target, all, dims, {1.0, 1.0, 1.0}, {3.0, 3.0, 3.0});
    EXPECT_TRUE(std::is_sorted(last.begin(), last.end()));
    EXPECT_EQ(std::adjacent_find(last.begin(), last.end()), last.end());
}

} // namespace optirad::tests

int main(int argc, char** argv) {
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
