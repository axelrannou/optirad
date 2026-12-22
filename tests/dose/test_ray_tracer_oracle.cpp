#include <gtest/gtest.h>

#include "../RayTracerOracle.hpp"
#include "dose/CudaRayTracer.hpp"
#include "dose/SiddonRayTracer.hpp"
#include "geometry/Grid.hpp"
#include "geometry/MathUtils.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string>
#include <vector>

// The oracle in RayTracerOracle.hpp is the only source of expected values here. Nothing in this
// file is derived from how a tracer clips, enumerates planes, or encodes a flat index.

namespace optirad::tests {
namespace {

/// A grid built the way DicomImporter builds one: dims = (Rows, Columns, slices), spacing =
/// (PixelSpacing[0], PixelSpacing[1], slice spacing), so index 0 is the DICOM row index and
/// advances along the ImageOrientationPatient column direction.
Grid dicomGrid(std::array<double, 6> iop, size_t rows, size_t cols, size_t slices,
               double rowSpacing, double colSpacing, double sliceSpacing, Vec3 origin) {
    Grid grid;
    grid.setDimensions(rows, cols, slices);
    grid.setSpacing(rowSpacing, colSpacing, sliceSpacing);
    grid.setOrigin(origin);
    grid.setImageOrientation(iop);
    return grid;
}

constexpr std::array<double, 6> kAxial = {1, 0, 0, 0, 1, 0};

/// Rays that cross the volume from as close to its corners as the fan gets, entering from outside.
/// Deliberately off every voxel-plane boundary: a ray that grazes a plane makes the crossing order,
/// not the geometry, the thing under test.
inline std::vector<Vec3> rayTargets(const Grid& grid) {
    std::vector<Vec3> targets;
    const auto dims = grid.getDimensions();
    const Vec3 lo = grid.voxelToPatient({-0.5, -0.5, -0.5});
    const Vec3 hi = grid.voxelToPatient({static_cast<double>(dims[0]) - 0.5,
                                        static_cast<double>(dims[1]) - 0.5,
                                        static_cast<double>(dims[2]) - 0.5});
    const Vec3 reach = vecSub(hi, lo);
    for (int r = 0; r < 24; ++r) {
        const double fx = 0.02 + 0.04 * static_cast<double>(r);
        const double fz = 0.03 + 0.037 * static_cast<double>(r);
        const double fy = 0.05 + 0.039 * static_cast<double>(r);
        targets.push_back({lo[0] + fx * reach[0], hi[1] + 40.0, lo[2] + fz * reach[2]});
        targets.push_back({lo[0] + fx * reach[0], lo[1] - 40.0, lo[2] + fz * reach[2]});
        targets.push_back({lo[0] + fx * reach[0], lo[1] + fy * reach[1], hi[2] + 30.0});
        targets.push_back({lo[0] + fx * reach[0], lo[1] + fy * reach[1], lo[2] - 30.0});
        targets.push_back({hi[0] + 30.0, lo[1] + fy * reach[1], lo[2] + fz * reach[2]});
    }
    return targets;
}

struct TraceReport {
    int rays = 0;
    int scored = 0;          // rays the oracle says cross the volume
    int badPath = 0;
    int badCrossings = 0;    // wrong voxel list or wrong per-voxel lengths
    int badDepth = 0;
    std::string firstProblem;
};

/// Trace every ray with the CPU Siddon tracer and score it against the oracle.
TraceReport scoreCpu(const Grid& grid, const std::vector<double>& density,
                     const std::vector<Vec3>& sources) {
    TraceReport report;
    for (const Vec3& source : sources) {
        for (const Vec3& target : rayTargets(grid)) {
            ++report.rays;
            const std::vector<OracleCrossing> truth = oracleCrossings(source, target, grid);
            if (!truth.empty()) ++report.scored;
            const RayTraceResult result = SiddonRayTracer::trace(source, target, grid,
                                                                 density.data());
            const std::string geometry = traceGeometryViolations(result, grid, source, target,
                                                                density.data());
            if (!geometry.empty()) {
                ++report.badPath;
                if (report.firstProblem.empty())
                    report.firstProblem = "source " + std::to_string(source[0]) + "," +
                        std::to_string(source[1]) + "," + std::to_string(source[2]) + " -> " +
                        std::to_string(target[0]) + "," + std::to_string(target[1]) + "," +
                        std::to_string(target[2]) + ": " + geometry;
                continue;
            }
            if (result.voxelIndices.size() != truth.size()) {
                ++report.badCrossings;
                if (report.firstProblem.empty())
                    report.firstProblem = "crossing count " +
                        std::to_string(result.voxelIndices.size()) + " vs oracle " +
                        std::to_string(truth.size());
                continue;
            }
            for (size_t s = 0; s < truth.size(); ++s) {
                if (result.voxelIndices[s] != truth[s].flat ||
                    std::abs(result.intersectionLengths[s] - truth[s].length) >
                        1e-9 * std::max(1.0, truth[s].length)) {
                    ++report.badCrossings;
                    if (report.firstProblem.empty())
                        report.firstProblem = "crossing " + std::to_string(s) + " traced (" +
                            std::to_string(result.voxelIndices[s]) + ", " +
                            std::to_string(result.intersectionLengths[s]) + " mm) vs oracle (" +
                            std::to_string(truth[s].flat) + ", " + std::to_string(truth[s].length) +
                            " mm)";
                    break;
                }
            }
            if (report.badCrossings && report.firstProblem.empty()) continue;
            const double depth = oracleMidpointDepth(source, target, grid, density.data());
            const double traced = result.densities.size() == result.intersectionLengths.size()
                ? [&] {
                      double cumulative = 0.0, mid = 0.0;
                      for (size_t s = 0; s < result.densities.size(); ++s) {
                          mid = cumulative + 0.5 * result.intersectionLengths[s] *
                                                    result.densities[s];
                          cumulative += result.intersectionLengths[s] * result.densities[s];
                      }
                      return mid;
                  }()
                : 0.0;
            if (std::abs(traced - depth) > 1e-9 * std::max(1.0, std::abs(depth))) {
                ++report.badDepth;
                if (report.firstProblem.empty())
                    report.firstProblem = "midpoint depth " + std::to_string(traced) + " vs oracle " +
                        std::to_string(depth);
            }
        }
    }
    return report;
}

void expectMatchesOracle(const TraceReport& report) {
    EXPECT_GT(report.scored, 0) << "no ray crossed the volume: the test would prove nothing";
    EXPECT_EQ(report.badPath, 0) << "first geometry violation - " << report.firstProblem;
    EXPECT_EQ(report.badCrossings, 0) << "first crossing violation - " << report.firstProblem;
    EXPECT_EQ(report.badDepth, 0) << "first depth violation - " << report.firstProblem;
}

// The grid the CPU/GPU identity test uses: 19x23x17 at 2x3x4 mm. Both in-plane axes differ from the
// other in extent AND spacing, so it exercises the clip box and the plane enumeration at once.
Grid triggeringGrid() {
    return dicomGrid(kAxial, 19, 23, 17, 2.0, 3.0, 4.0, Vec3{-20.0, -30.0, -32.0});
}

const std::vector<Vec3> kSources{{0.0, -1000.0, 0.0}, {500.0, 700.0, -600.0},
                                 {-40.0, -60.0, -50.0}};

} // namespace

// ============================================================================
// The oracle must not fire on a grid the tracers were always right about
// ============================================================================

TEST(RayTracerOracleTest, IsotropicInPlaneGridIsAlreadyConsistent) {
    // 512x512 square pixels is the shape of every shipped CT series; a grid like it must score zero
    // violations both before and after any change, otherwise the oracle is not measuring the tracer.
    const Grid square = dicomGrid(kAxial, 64, 64, 12, 1.5, 1.5, 3.0, Vec3{-48.0, -48.0, -18.0});
    expectMatchesOracle(scoreCpu(square, geographicDensity(square), kSources));

    // Anisotropic z with square in-plane axes is the other shape that must stay clean.
    const Grid zAniso = dicomGrid(kAxial, 40, 40, 9, 2.0, 2.0, 5.0, Vec3{-40.0, -40.0, -20.0});
    expectMatchesOracle(scoreCpu(zAniso, geographicDensity(zAniso), kSources));
}

// ============================================================================
// A segment that enters the volume without crossing an interior plane
// ============================================================================

TEST(RayTracerOracleTest, SegmentCrossingNoInteriorPlaneIsStillScored) {
    // The clip and the plane enumeration are separate decisions: a segment can be inside the index
    // box while crossing none of its interior planes, and the crossing it does make is the scored
    // path. Returning nothing when the plane list comes back empty loses it.
    const Grid grid = dicomGrid(kAxial, 200, 200, 40, 2.0, 2.0, 2.0,
                                Vec3{-137.3, 58.9, -203.1});
    const std::vector<double> density = geographicDensity(grid);
    int scored = 0;
    for (const Vec3& source : kSources) {
        for (const Vec3& far : rayTargets(grid)) {
            // Stop the same ray just past the entry face, so it crosses no interior plane.
            double enter = 0.0, leave = 0.0;
            if (!clipToIndexBox(grid, source, far, enter, leave)) continue;
            const Vec3 dir = vecSub(far, source);
            const Vec3 target = vecAdd(source, vecScale(dir, enter + 1e-4 * (leave - enter)));
            const auto oracle = oracleCrossings(source, target, grid);
            ASSERT_FALSE(oracle.empty());
            const double truth = oracleMidpointDepth(source, target, grid, density.data());
            ASSERT_GT(truth, 0.0);
            ++scored;

            const RayTraceResult traced = SiddonRayTracer::trace(source, target, grid,
                                                                  density.data());
            EXPECT_EQ(traced.voxelIndices.size(), oracle.size()) << "ray " << far[0];
            double path = 0.0;
            for (size_t s = 0; s < traced.intersectionLengths.size(); ++s)
                path += traced.intersectionLengths[s];
            double truthPath = 0.0;
            for (const OracleCrossing& crossing : oracle) truthPath += crossing.length;
            EXPECT_NEAR(path, truthPath, 1e-9) << "ray " << far[0];
            const auto cpu = SiddonRayTracer::traceRadDepth(source, target, grid, density.data());
            EXPECT_NEAR(cpu.empty() ? 0.0 : cpu.back().second, truth, 1e-9) << "ray " << far[0];
        }
    }
    EXPECT_GT(scored, 0);

#ifdef OPTIRAD_HAS_CUDA
    CudaRayTracer tracer(grid, density.data());
    std::vector<Vec3> targets;
    for (const Vec3& far : rayTargets(grid)) {
        double enter = 0.0, leave = 0.0;
        if (!clipToIndexBox(grid, kSources[0], far, enter, leave)) continue;
        targets.push_back(vecAdd(kSources[0], vecScale(vecSub(far, kSources[0]),
                                                       enter + 1e-4 * (leave - enter))));
    }
    ASSERT_FALSE(targets.empty());
    const std::vector<double> depths = tracer.depths(kSources[0], targets);
    for (size_t ray = 0; ray < targets.size(); ++ray) {
        EXPECT_NEAR(depths[ray], oracleMidpointDepth(kSources[0], targets[ray], grid,
                                                     density.data()), 1e-7)
            << "ray " << ray;
    }
#endif
}

// ============================================================================
// (a) the clip box, and (b) the plane enumeration
// ============================================================================

TEST(RayTracerOracleTest, NonSquareInPlaneExtentTracesTheVoxelsTheRayCrosses) {
    // Rows != Columns: the clip box is transposed against the bounds check it feeds.
    const Grid grid = dicomGrid(kAxial, 19, 23, 17, 2.0, 2.0, 4.0, Vec3{-20.0, -30.0, -32.0});
    ASSERT_NE(grid.getDimensions()[0], grid.getDimensions()[1]);
    expectMatchesOracle(scoreCpu(grid, geographicDensity(grid), kSources));
}

TEST(RayTracerOracleTest, AnisotropicInPlaneSpacingTracesTheVoxelsTheRayCrosses) {
    const Grid grid = triggeringGrid();
    ASSERT_NE(grid.getSpacing()[0], grid.getSpacing()[1]);
    expectMatchesOracle(scoreCpu(grid, geographicDensity(grid), kSources));
}

TEST(RayTracerOracleTest, EqualInPlaneExtentsWithTransposedSpacingStillEnumerateEveryPlane) {
    // 5 rows at 10 mm and 10 columns at 5 mm span the SAME 50 mm along both in-plane LPS axes, so
    // the clip box alone cannot notice anything. What breaks is the plane enumeration: the walk
    // steps by the wrong spacing and skips every other voxel along one axis. The total path length
    // is unchanged; the crossing list is not.
    const Grid grid = dicomGrid(kAxial, 5, 10, 5, 10.0, 5.0, 10.0, Vec3{0.0, 0.0, 0.0});
    ASSERT_EQ(grid.getDimensions()[0] * grid.getSpacing()[0],
              grid.getDimensions()[1] * grid.getSpacing()[1]);
    const TraceReport report = scoreCpu(grid, geographicDensity(grid), kSources);
    EXPECT_GT(report.scored, 0);
    EXPECT_EQ(report.badCrossings, 0) << "first crossing violation - " << report.firstProblem;
    EXPECT_EQ(report.badPath, 0) << "first geometry violation - " << report.firstProblem;
    EXPECT_EQ(report.badDepth, 0) << "first depth violation - " << report.firstProblem;
}

TEST(RayTracerOracleTest, RadDepthMatchesTheOracleOnATriggeringGrid) {
    const Grid grid = triggeringGrid();
    const std::vector<double> density = geographicDensity(grid);
    int scored = 0;
    for (const Vec3& source : kSources) {
        for (const Vec3& target : rayTargets(grid)) {
            const auto traced = SiddonRayTracer::traceRadDepth(source, target, grid, density.data());
            const double truth = oracleMidpointDepth(source, target, grid, density.data());
            if (truth == 0.0) {
                EXPECT_TRUE(traced.empty());
                continue;
            }
            ++scored;
            ASSERT_FALSE(traced.empty());
            EXPECT_NEAR(traced.back().second, truth, 1e-9 * std::max(1.0, truth));
        }
    }
    EXPECT_GT(scored, 0);
}

// ============================================================================
// The density a ray reads must come from the DICOM slot the ray physically occupies
// ============================================================================

TEST(RayTracerOracleTest, DensityIsReadFromTheSlotThatHoldsTheVoxelTheRayIsIn) {
    // Independent of Grid: the slot and the box are computed straight from the DICOM tags. PixelData
    // is stored row-major, so the voxel at row r, column c, slice s lives at
    // r*Columns + c + s*Rows*Columns, and with the axial orientation row r advances along LPS +y
    // (PixelSpacing[0]) while column c advances along LPS +x (PixelSpacing[1]).
    const size_t rows = 19, cols = 23, slices = 17;
    const double rowSpacing = 2.0, colSpacing = 3.0, sliceSpacing = 4.0;
    const Vec3 origin{-20.0, -30.0, -32.0};   // LPS of voxel (0, 0, 0)
    const Grid grid = dicomGrid(kAxial, rows, cols, slices, rowSpacing, colSpacing, sliceSpacing,
                                origin);

    // The volume's LPS bounds and the entry distance, from the tags alone: the traced lengths cover
    // only the part of the segment inside the volume, so the walk has to start there.
    const Vec3 lo{origin[0] - colSpacing * 0.5, origin[1] - rowSpacing * 0.5,
                  origin[2] - sliceSpacing * 0.5};
    const Vec3 hi{origin[0] + (static_cast<double>(cols) - 0.5) * colSpacing,
                  origin[1] + (static_cast<double>(rows) - 0.5) * rowSpacing,
                  origin[2] + (static_cast<double>(slices) - 0.5) * sliceSpacing};

    auto slotMarker = [rows, cols](size_t r, size_t c, size_t s) {
        return 1.0 + static_cast<double>(r) * 1e-2 + static_cast<double>(c) * 1e-5 +
               static_cast<double>(s) * 1e-8;
    };
    std::vector<double> density(rows * cols * slices, 0.0);
    for (size_t s = 0; s < slices; ++s)
        for (size_t r = 0; r < rows; ++r)
            for (size_t c = 0; c < cols; ++c)
                density[r * cols + c + s * rows * cols] = slotMarker(r, c, s);

    int scored = 0;
    for (const Vec3& source : kSources) {
        for (const Vec3& target : rayTargets(grid)) {
            const Vec3 direction = vecSub(target, source);
            const double distance = norm(direction);
            double enter = 0.0, leave = distance;
            bool inside = true;
            for (int a = 0; a < 3; ++a) {
                if (std::abs(direction[a]) < 1e-12) {
                    inside = inside && source[a] >= lo[a] && source[a] <= hi[a];
                    continue;
                }
                double ta = (lo[a] - source[a]) * distance / direction[a];
                double tb = (hi[a] - source[a]) * distance / direction[a];
                if (ta > tb) std::swap(ta, tb);
                enter = std::max(enter, ta);
                leave = std::min(leave, tb);
            }
            if (!inside || !(enter < leave)) continue;

            const RayTraceResult result = SiddonRayTracer::trace(source, target, grid,
                                                                density.data());
            double walked = enter;
            for (size_t seg = 0; seg < result.voxelIndices.size(); ++seg) {
                walked += 0.5 * result.intersectionLengths[seg];
                const Vec3 point = vecAdd(source, vecScale(direction, walked / distance));
                walked += 0.5 * result.intersectionLengths[seg];
                const long long r = std::llround((point[1] - origin[1]) / rowSpacing);
                const long long c = std::llround((point[0] - origin[0]) / colSpacing);
                const long long s = std::llround((point[2] - origin[2]) / sliceSpacing);
                if (r < 0 || r >= static_cast<long long>(rows) || c < 0 ||
                    c >= static_cast<long long>(cols) || s < 0 ||
                    s >= static_cast<long long>(slices)) continue;
                ++scored;
                EXPECT_EQ(result.densities[seg], slotMarker(r, c, s))
                    << "segment " << seg << " of a ray through the voxel at row " << r
                    << ", column " << c << ", slice " << s;
                EXPECT_EQ(result.voxelIndices[seg],
                          static_cast<size_t>(r) * cols + static_cast<size_t>(c) +
                              static_cast<size_t>(s) * rows * cols);
            }
        }
    }
    EXPECT_GT(scored, 0);
}

// ============================================================================
// A non-default orientation: the fix must follow the orientation, not assume axial
// ============================================================================

/// Trace one grid against the oracle.
int countViolations(const Grid& grid) {
    const std::vector<double> density = geographicDensity(grid);
    int scored = 0, bad = 0;
    for (const Vec3& source : kSources) {
        for (const Vec3& target : rayTargets(grid)) {
            const RayTraceResult result = SiddonRayTracer::trace(source, target, grid,
                                                                density.data());
            const std::vector<OracleCrossing> truth = oracleCrossings(source, target, grid);
            if (truth.empty()) {
                if (!result.voxelIndices.empty()) ++bad;
                continue;
            }
            ++scored;
            if (result.voxelIndices.size() != truth.size()) { ++bad; continue; }
            for (size_t s = 0; s < truth.size(); ++s) {
                if (result.voxelIndices[s] != truth[s].flat ||
                    std::abs(result.intersectionLengths[s] - truth[s].length) >
                        1e-9 * std::max(1.0, truth[s].length)) {
                    ++bad;
                    break;
                }
            }
        }
    }
    EXPECT_GT(scored, 0) << "no ray crossed the volume: the test would prove nothing";
    return bad;
}

TEST(RayTracerOracleTest, RotatedInPlaneOrientationTracesTheVoxelsTheRayCrosses) {
    // rowDir = +y, colDir = -x: index 0 advances along -x and index 1 along +y. This pins that the
    // tracer follows the orientation rather than assuming axial, and it is what an x/y swap fails.
    // It does NOT pin which side of the direction matrix the index axes are: a signed permutation
    // makes that matrix symmetric, so rows and columns give the same answer. The two non-symmetric
    // cases below are the ones that decide it.
    EXPECT_EQ(countViolations(dicomGrid({0, 1, 0, -1, 0, 0}, 19, 23, 17, 2.0, 3.0, 4.0,
                                        Vec3{-20.0, -30.0, -32.0})), 0);

    // A 20 degree couch tilt: the direction matrix is orthonormal but NOT symmetric, so projecting
    // onto its rows instead of its columns gives a different, wrong answer. A tilted couch is an
    // ordinary clinical setup, which makes this the least exotic way to tell the two apart.
    EXPECT_EQ(countViolations(dicomGrid({1, 0, 0, 0, 0.93969262078590843, 0.34202014332566871},
                                        19, 23, 17, 2.0, 3.0, 4.0, Vec3{-20.0, -30.0, -32.0})), 0);

    // A 45 degree rotation with one cosine sign flipped: also non-symmetric, and in-plane only.
    EXPECT_EQ(countViolations(dicomGrid({0.70710678118654757, 0.70710678118654757, 0,
                                         0.70710678118654757, -0.70710678118654757, 0},
                                        19, 23, 17, 2.0, 3.0, 4.0, Vec3{-20.0, -30.0, -32.0})), 0);
}

// ============================================================================
// The GPU path follows the orientation too
// ============================================================================

TEST(RayTracerOracleTest, GpuFollowsANonSymmetricOrientation) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    const Grid grid = dicomGrid({1, 0, 0, 0, 0.93969262078590843, 0.34202014332566871},
                                19, 23, 17, 2.0, 3.0, 4.0, Vec3{-20.0, -30.0, -32.0});
    const std::vector<double> density = geographicDensity(grid);
    CudaRayTracer tracer(grid, density.data());
    int scored = 0;
    for (const Vec3& source : kSources) {
        const std::vector<Vec3> targets = rayTargets(grid);
        const std::vector<double> depths = tracer.depths(source, targets);
        ASSERT_EQ(depths.size(), targets.size());
        for (size_t ray = 0; ray < targets.size(); ++ray) {
            const double truth = oracleMidpointDepth(source, targets[ray], grid, density.data());
            if (truth == 0.0) { EXPECT_EQ(0.0, depths[ray]); continue; }
            ++scored;
            EXPECT_NEAR(depths[ray], truth, 1e-7) << "ray " << ray;
        }
    }
    EXPECT_GT(scored, 0);
#endif
}

// ============================================================================
// The GPU path, against the oracle rather than against the CPU
// ============================================================================

TEST(RayTracerOracleTest, GpuRadDepthMatchesTheOracleOnATriggeringGrid) {
#ifndef OPTIRAD_HAS_CUDA
    GTEST_SKIP() << "CUDA backend not compiled";
#else
    const Grid grid = triggeringGrid();
    const std::vector<double> density = geographicDensity(grid);
    CudaRayTracer tracer(grid, density.data());
    int scored = 0;
    for (const Vec3& source : kSources) {
        const std::vector<Vec3> targets = rayTargets(grid);
        const std::vector<double> depths = tracer.depths(source, targets);
        ASSERT_EQ(depths.size(), targets.size());
        for (size_t ray = 0; ray < targets.size(); ++ray) {
            const double truth = oracleMidpointDepth(source, targets[ray], grid, density.data());
            if (truth == 0.0) {
                EXPECT_EQ(0.0, depths[ray]);
                continue;
            }
            ++scored;
            // 1e-7 absolute: the same bound the CPU/GPU identity test uses, for the incremental
            // crossing recurrence in the kernel.
            EXPECT_NEAR(depths[ray], truth, 1e-7) << "ray " << ray;
        }
    }
    EXPECT_GT(scored, 0);
#endif
}

} // namespace optirad::tests
