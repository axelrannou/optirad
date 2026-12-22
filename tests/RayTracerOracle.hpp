#pragma once

// Convention-independent yardstick for the Siddon ray tracers.
//
// Every geometric quantity here is derived from Grid::voxelToPatient, which is where the
// index-to-patient mapping is defined. Neither tracer's clip box, plane enumeration or flat-index
// arithmetic is consulted, so a CPU-vs-GPU comparison - which can only detect the two disagreeing
// with each other - cannot stand in for this. The index-axis convention itself is stated in
// docs/dose.md, "Index axes and dose grids"; the storage order asserted against is the one
// DicomImporter fills.

#include "dose/SiddonRayTracer.hpp"
#include "geometry/Grid.hpp"
#include "geometry/MathUtils.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

namespace optirad::tests {

/// The index-space frame of a grid, recovered from the forward map alone.
struct IndexFrame {
    Vec3 origin;      ///< Patient position of index (0, 0, 0).
    Vec3 unit[3];     ///< Unit vector along which index axis a advances.
    double step[3];   ///< Physical size of one step of index axis a.
};

inline IndexFrame indexFrame(const Grid& grid) {
    IndexFrame frame;
    frame.origin = grid.voxelToPatient({0.0, 0.0, 0.0});
    for (int axis = 0; axis < 3; ++axis) {
        Vec3 index{0.0, 0.0, 0.0};
        index[axis] = 1.0;
        const Vec3 advance = vecSub(grid.voxelToPatient(index), frame.origin);
        frame.step[axis] = norm(advance);
        frame.unit[axis] = vecScale(advance, 1.0 / frame.step[axis]);
    }
    return frame;
}

inline Vec3 frameToIndex(const IndexFrame& frame, const Vec3& patient) {
    const Vec3 offset = vecSub(patient, frame.origin);
    return {dot(frame.unit[0], offset) / frame.step[0],
            dot(frame.unit[1], offset) / frame.step[1],
            dot(frame.unit[2], offset) / frame.step[2]};
}

inline Vec3 indexToFrame(const IndexFrame& frame, const Vec3& index) {
    Vec3 point = frame.origin;
    for (int axis = 0; axis < 3; ++axis)
        point = vecAdd(point, vecScale(frame.unit[axis], index[axis] * frame.step[axis]));
    return point;
}

/// Where the ray from `source` toward `target` enters and leaves the index box, as fractions of the
/// source->target segment. Returns false when the segment misses the box.
inline bool clipToIndexBox(const Grid& grid, const Vec3& source, const Vec3& target,
                           double& alphaMin, double& alphaMax) {
    const IndexFrame frame = indexFrame(grid);
    const auto dims = grid.getDimensions();
    const Vec3 direction = vecSub(target, source);
    alphaMin = 0.0;
    alphaMax = 1.0;
    for (int a = 0; a < 3; ++a) {
        const double extent = a == 0 ? static_cast<double>(dims[0])
                            : a == 1 ? static_cast<double>(dims[1])
                                     : static_cast<double>(dims[2]);
        const double start = dot(frame.unit[a], vecSub(source, frame.origin)) / frame.step[a];
        const double velocity = dot(frame.unit[a], direction) / frame.step[a];
        if (std::abs(velocity) < 1e-12) {
            if (start < -0.5 || start > extent - 0.5) return false;
            continue;
        }
        const double first = (-0.5 - start) / velocity;
        const double last = (extent - 0.5 - start) / velocity;
        alphaMin = std::max(alphaMin, std::min(first, last));
        alphaMax = std::min(alphaMax, std::max(first, last));
    }
    return alphaMin < alphaMax;
}

/// One voxel a ray crosses, in the order the ray meets it.
struct OracleCrossing {
    size_t flat;   ///< DICOM storage position of the voxel.
    size_t i, j, k;
    double length;
};

/// The voxels the segment source->target crosses and the length of each crossing, found by clipping
/// the ray to the index box and cutting it at the index-space half-integer planes.
inline std::vector<OracleCrossing> oracleCrossings(const Vec3& source, const Vec3& target,
                                                   const Grid& grid) {
    std::vector<OracleCrossing> crossings;
    const auto dims = grid.getDimensions();
    const size_t nx = dims[0], ny = dims[1], nz = dims[2];
    if (nx == 0 || ny == 0 || nz == 0) return crossings;

    const IndexFrame frame = indexFrame(grid);
    const Vec3 direction = vecSub(target, source);
    const double distance = norm(direction);
    if (distance < 1e-10) return crossings;

    const double extent[3] = {static_cast<double>(nx), static_cast<double>(ny),
                              static_cast<double>(nz)};
    Vec3 start, velocity;
    for (int a = 0; a < 3; ++a) {
        start[a] = dot(frame.unit[a], vecSub(source, frame.origin)) / frame.step[a];
        velocity[a] = dot(frame.unit[a], direction) / frame.step[a];
    }

    double alphaMin = 0.0, alphaMax = 1.0;
    for (int a = 0; a < 3; ++a) {
        if (std::abs(velocity[a]) < 1e-12) {
            if (start[a] < -0.5 || start[a] > extent[a] - 0.5) return crossings;
            continue;
        }
        const double first = (-0.5 - start[a]) / velocity[a];
        const double last = (extent[a] - 0.5 - start[a]) / velocity[a];
        alphaMin = std::max(alphaMin, std::min(first, last));
        alphaMax = std::min(alphaMax, std::max(first, last));
    }
    if (!(alphaMin < alphaMax)) return crossings;
    std::vector<double> alphas;
    alphas.reserve(nx + ny + nz + 6);
    for (int a = 0; a < 3; ++a) {
        if (std::abs(velocity[a]) < 1e-12) continue;
        for (size_t plane = 0; plane <= static_cast<size_t>(extent[a]); ++plane) {
            const double alpha = ((static_cast<double>(plane) - 0.5) - start[a]) / velocity[a];
            if (alpha > alphaMin && alpha < alphaMax) alphas.push_back(alpha);
        }
    }
    alphas.push_back(alphaMin);
    alphas.push_back(alphaMax);
    std::sort(alphas.begin(), alphas.end());
    alphas.erase(std::unique(alphas.begin(), alphas.end(),
                             [](double a, double b) { return std::abs(a - b) < 1e-12; }),
                 alphas.end());

    for (size_t s = 0; s + 1 < alphas.size(); ++s) {
        const Vec3 mid = frameToIndex(frame, vecAdd(source, vecScale(direction,
                                       0.5 * (alphas[s] + alphas[s + 1]))));
        const long long i = std::llround(mid[0]), j = std::llround(mid[1]), k = std::llround(mid[2]);
        if (i < 0 || i >= static_cast<long long>(nx) || j < 0 || j >= static_cast<long long>(ny) ||
            k < 0 || k >= static_cast<long long>(nz)) continue;
        crossings.push_back({static_cast<size_t>(i) * ny + static_cast<size_t>(j) +
                                 static_cast<size_t>(k) * nx * ny,
                             static_cast<size_t>(i), static_cast<size_t>(j),
                             static_cast<size_t>(k), (alphas[s + 1] - alphas[s]) * distance});
    }
    return crossings;
}

/// The radiological depth Siddon's midpoint rule assigns to the last crossing of the ray.
inline double oracleMidpointDepth(const Vec3& source, const Vec3& target, const Grid& grid,
                                  const double* density) {
    double cumulative = 0.0, midpoint = 0.0;
    for (const OracleCrossing& crossing : oracleCrossings(source, target, grid)) {
        const double rho = density ? density[crossing.flat] : 1.0;
        midpoint = cumulative + 0.5 * crossing.length * rho;
        cumulative += crossing.length * rho;
    }
    return midpoint;
}

/// Flat storage position of a traced index, and its inverse.
inline void decodeFlat(size_t flat, const Grid& grid, size_t& i, size_t& j, size_t& k) {
    const auto dims = grid.getDimensions();
    k = flat / (dims[0] * dims[1]);
    const size_t rem = flat % (dims[0] * dims[1]);
    i = rem / dims[1];
    j = rem % dims[1];
}

/// A density buffer in which each value is a function of the LPS position of the voxel stored at
/// that slot, so a read from the wrong slot cannot be mistaken for a rounding difference.
inline std::vector<double> geographicDensity(const Grid& grid) {
    const IndexFrame frame = indexFrame(grid);
    std::vector<double> density(grid.getNumVoxels(), 0.0);
    for (size_t flat = 0; flat < density.size(); ++flat) {
        size_t i, j, k;
        decodeFlat(flat, grid, i, j, k);
        const Vec3 centre = indexToFrame(frame, {static_cast<double>(i), static_cast<double>(j),
                                                static_cast<double>(k)});
        density[flat] = 1.0 + centre[0] * 1e-3 + centre[1] * 1e-7 + centre[2] * 1e-11;
    }
    return density;
}

/// Every way in which a traced result disagrees with the grid's own geometry: a path that is not the
/// true chord, a segment that leaves the voxel it names, a voxel named twice, or a density read from
/// a slot other than the one the result names. An empty string means the result is geometrically
/// consistent.
inline std::string traceGeometryViolations(const RayTraceResult& result, const Grid& grid,
                                           const Vec3& source, const Vec3& target,
                                           const double* density) {
    std::ostringstream problems;
    const IndexFrame frame = indexFrame(grid);
    const Vec3 direction = vecSub(target, source);
    const double distance = norm(direction);
    if (distance < 1e-10) return problems.str();
    const auto dims = grid.getDimensions();

    double alphaMin = 0.0, alphaMax = 1.0;
    const bool hits = clipToIndexBox(grid, source, target, alphaMin, alphaMax);
    const double truth = hits ? (alphaMax - alphaMin) * distance : 0.0;

    double traced = 0.0;
    for (double length : result.intersectionLengths) traced += length;
    if (std::abs(traced - truth) > 1e-7 * std::max(1.0, truth))
        problems << "path " << traced << " mm vs true chord " << truth << " mm; ";

    // The traced lengths cover only the clipped part of the segment, so the walk is anchored at the
    // entry point the grid's own index box implies.
    double walked = hits ? alphaMin * distance : 0.0;

    std::vector<char> seen(grid.getNumVoxels(), 0);
    for (size_t s = 0; s < result.voxelIndices.size(); ++s) {
        const size_t flat = result.voxelIndices[s];
        size_t i, j, k;
        decodeFlat(flat, grid, i, j, k);
        if (i >= dims[0] || j >= dims[1] || k >= dims[2]) {
            problems << "index " << flat << " names no voxel";
            break;
        }
        if (seen[flat]) {
            problems << "voxel (" << i << "," << j << "," << k << ") named twice; ";
            continue;
        }
        seen[flat] = 1;

        const double length = result.intersectionLengths[s];
        const Vec3 mid = vecAdd(source, vecScale(direction, (walked + 0.5 * length) / distance));
        walked += length;
        // A segment whose midpoint is not in the voxel it names was cut at planes that are not this
        // grid's voxel planes, or names the wrong voxel.
        const Vec3 index = frameToIndex(frame, mid);
        if (std::abs(static_cast<double>(i) - index[0]) > 0.5 ||
            std::abs(static_cast<double>(j) - index[1]) > 0.5 ||
            std::abs(static_cast<double>(k) - index[2]) > 0.5) {
            problems << "segment " << s << " (" << length << " mm) is not in voxel (" << i << ","
                     << j << "," << k << ") but in (" << index[0] << "," << index[1] << ","
                     << index[2] << "); ";
        }
        if (density && s < result.densities.size() && result.densities[s] != density[flat])
            problems << "segment " << s << " read density " << result.densities[s] << " not "
                     << density[flat] << "; ";
    }
    return problems.str();
}

} // namespace optirad::tests
