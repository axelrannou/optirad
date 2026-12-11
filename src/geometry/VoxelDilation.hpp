#pragma once

#include <vector>
#include <array>
#include <set>
#include <cmath>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <iostream>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace optirad {

namespace voxel_dilation {

/// States of a slot in the flat occupancy grid (one byte per linear voxel index).
/// 0 means "blocked": outside the patient surface, so it can never be claimed by
/// the expansion. Patient-surface voxels start as kAvailable. A voxel that
/// enters the result (target seed or newly dilated) becomes kTaken, which is what
/// makes every voxel be reported exactly once.
///
/// The parallel claim is a branch-free test-and-clear of kAvailable, so a claim
/// leaves the slot at 0; 0 and kTaken are then equivalent ("not claimable"),
/// kTaken only ever being written by the sequential seeding pass that dedupes
/// repeated target indices.
inline constexpr std::uint8_t kAvailable = 1u;
inline constexpr std::uint8_t kTaken     = 2u;

} // namespace voxel_dilation

/// Performs 3D morphological dilation on a set of voxel indices.
///
/// Expands the target voxel set by the given margin (in mm) using
/// 26-connectivity. The expansion is constrained to stay within the
/// patient surface (union of all structure voxels).
///
/// The algorithm runs `maxIter` rounds of one-voxel-per-active-axis expansion.
/// Only the *frontier* is expanded each round: the whole target set on the first
/// round, afterwards only the voxels claimed by the previous round. Since the
/// per-round neighbourhood only ever shrinks, expanding the entire enlarged set
/// (as earlier versions did) cannot yield a voxel the frontier-only version did
/// not already yield, so the two are equivalent while the frontier version does
/// O(newly added) work per round instead of O(total) work.
///
/// Membership is answered from a flat byte grid over the linear index space
/// rather than a balanced tree, and the frontier scan is OpenMP-parallel. The
/// grid is sized `max(ny*nx*nz, largest input index + 1)`: the first term bounds
/// every index the expansion itself can generate (see the out-of-range note
/// below), the second term keeps the grid large enough for the input indices
/// actually supplied.
///
/// Out-of-range input indices
/// --------------------------
/// Indices are *not* validated against `dimensions`. An index at or beyond
/// `ny*nx*nz` is out of range, and such an index decomposes to subscripts that
/// can pass the border test (index 1055 on a 10x10x10 grid has slice 10, which
/// is neither 0 nor nz-1 = 9), so it must be excluded from expansion explicitly
/// or its neighbours are written past the grid. The contract here is:
///   - a target index is always part of the result, in range or not;
///   - only in-range voxels are ever expanded from, so no out-of-range index is
///     ever *generated*, and the largest index the expansion can touch is
///     ny*nx*nz - 1;
///   - out-of-range entries of `allVoxelIndices` are inert, as they were before
///     (they could only ever be looked up, never emitted).
/// This differs from the previous `std::set`-based version, which expanded
/// out-of-range target indices too and so added their modulo-neighbours whenever
/// those happened to lie in the patient surface. That behaviour was an artefact
/// of unvalidated input rather than an intent, and it is not reproduced here;
/// callers must not rely on out-of-range indices seeding anything.
///
/// @param targetVoxelIndices   0-based linear indices of target voxels
/// @param allVoxelIndices      0-based linear indices of all structure voxels (patient surface)
/// @param dimensions           Grid dimensions {ny, nx, nz}
/// @param spacing              Grid spacing {dy, dx, dz} in mm
/// @param margin               Margin to expand in mm {mx, my, mz}
/// @return                     Expanded set of voxel indices, ascending and unique
inline std::vector<size_t> dilateVoxels(
    const std::vector<size_t>& targetVoxelIndices,
    const std::set<size_t>& allVoxelIndices,
    const std::array<size_t, 3>& dimensions,
    const std::array<double, 3>& spacing,
    const std::array<double, 3>& margin)
{
    size_t ny = dimensions[0];
    size_t nx = dimensions[1];
    size_t nz = dimensions[2];
    const size_t plane = ny * nx;
    const size_t voxelCount = plane * nz;  // one past the largest in-range index

    // Number of voxels to expand in each axis
    int voxelMarginY = static_cast<int>(std::round(margin[0] / spacing[0]));
    int voxelMarginX = static_cast<int>(std::round(margin[1] / spacing[1]));
    int voxelMarginZ = static_cast<int>(std::round(margin[2] / spacing[2]));
    int maxIter = std::max({voxelMarginY, voxelMarginX, voxelMarginZ});

    if (maxIter <= 0) {
        return targetVoxelIndices;
    }

#ifdef _OPENMP
    std::cout << "  Performing 3D dilation with OpenMP (" << omp_get_max_threads()
              << " threads, " << maxIter << " iterations)..." << std::flush;
#else
    std::cout << "  Performing 3D dilation sequentially (" << maxIter << " iterations)..." << std::flush;
#endif

    // ---- Flat occupancy grid over the linear index space --------------------
    // See the doc comment for what bounds the size. size_t max is excluded from
    // the sizing so a bogus index cannot overflow the allocation.
    size_t gridSize = voxelCount;
    for (size_t idx : allVoxelIndices) {
        if (idx < std::numeric_limits<size_t>::max()) {
            gridSize = std::max(gridSize, idx + 1);
        }
    }
    for (size_t idx : targetVoxelIndices) {
        if (idx < std::numeric_limits<size_t>::max()) {
            gridSize = std::max(gridSize, idx + 1);
        }
    }

    std::vector<std::uint8_t> occ(gridSize, 0);
    for (size_t idx : allVoxelIndices) {
        if (idx < gridSize) occ[idx] = voxel_dilation::kAvailable;
    }

    // ---- Seed the result with the target ------------------------------------
    // The target belongs to the result whether or not it lies inside the patient
    // surface, exactly as in the previous set-based version. Duplicates are
    // removed by the final sort/unique (the old code got that from std::set).
    //
    // enlargedList starts as the target as given, so out-of-range indices stay in
    // the result even though they are never expanded from (see the class doc).
    std::vector<size_t> enlargedList = targetVoxelIndices;

    std::vector<size_t> frontier;
    frontier.reserve(targetVoxelIndices.size());
    for (size_t idx : targetVoxelIndices) {
        // Only the allocation bound is tested here: gridSize covers every input
        // index except size_t max, so this is what keeps the occ[] write below in
        // bounds. Whether a seeded voxel may actually be expanded from is decided
        // by the range test in the subscript pass, which is the real defence
        // against writing off the end of the grid.
        if (idx >= gridSize) {
            frontier.push_back(idx);
            continue;
        }
        if (occ[idx] == voxel_dilation::kTaken) continue;  // already seeded
        occ[idx] = voxel_dilation::kTaken;
        frontier.push_back(idx);
    }

    for (int cnt = 1; cnt <= maxIter; ++cnt) {
        if (frontier.empty()) break;

        // Which axes are active this iteration
        const size_t dy = (voxelMarginY >= cnt) ? 1u : 0u;
        const size_t dx = (voxelMarginX >= cnt) ? 1u : 0u;
        const size_t dz = (voxelMarginZ >= cnt) ? 1u : 0u;

        // Decompose frontier voxels to subscripts and drop the border ones (they
        // cannot expand without leaving the grid), keeping the linear index so
        // the neighbour offsets below are plain additions. Column-major:
        // index = row + col*ny + slice*ny*nx.
        std::vector<size_t> subs;
        subs.reserve(frontier.size());
        for (size_t idx : frontier) {
            // The border test below is subscript-based and an out-of-range index
            // can satisfy it (index 1055 on a 10x10x10 grid has slice 10, which
            // is neither 0 nor nz-1 = 9), so the range check has to be explicit:
            // without it the neighbours of such a voxel are written past the
            // grid. This is the invariant that keeps every candidate index
            // within [0, voxelCount).
            if (idx >= voxelCount) continue;
            size_t row   = idx % ny;
            size_t col   = (idx / ny) % nx;
            size_t slice = idx / plane;

            if (row == 0 || row == ny - 1 ||
                col == 0 || col == nx - 1 ||
                slice == 0 || slice == nz - 1) {
                continue;
            }
            subs.push_back(idx);
        }

        // The neighbour offsets used by this round. On an axis that is inactive
        // this round (d* == 0) the -1/0/+1 steps all collapse onto the same
        // offset, so only the zero step is emitted: the result is exactly the
        // distinct neighbourhood (26 when all three axes are active, 8 for two,
        // 2 for one) instead of 26 entries of which most repeat. Repeats were
        // harmless - the atomic claim is idempotent - but they tripled the
        // atomic traffic on the rounds that scan the largest frontiers.
        std::vector<ptrdiff_t> offsets;
        offsets.reserve(26);
        for (ptrdiff_t di = -1; di <= 1; ++di) {
            if (dy == 0 && di != 0) continue;
            for (ptrdiff_t dj = -1; dj <= 1; ++dj) {
                if (dx == 0 && dj != 0) continue;
                for (ptrdiff_t dk = -1; dk <= 1; ++dk) {
                    if (dz == 0 && dk != 0) continue;
                    if (di == 0 && dj == 0 && dk == 0) continue;
                    ptrdiff_t off = di * static_cast<ptrdiff_t>(dy)
                                  + dj * static_cast<ptrdiff_t>(dx) * static_cast<ptrdiff_t>(ny)
                                  + dk * static_cast<ptrdiff_t>(dz) * static_cast<ptrdiff_t>(plane);
                    offsets.push_back(off);
                }
            }
        }

        // Next round's frontier: the voxels newly claimed this round. A claim is
        // an atomic test-and-clear of kAvailable, so each voxel is claimed - and
        // therefore reported - exactly once whatever the thread interleaving.
        // The result is a set, so the per-thread order does not matter and the
        // output is deterministic.
        std::vector<size_t> nextFrontier;

#ifdef _OPENMP
        std::vector<std::vector<size_t>> threadBuffers(omp_get_max_threads());

        #pragma omp parallel
        {
            auto& localBuffer = threadBuffers[omp_get_thread_num()];

            #pragma omp for schedule(static)
            for (long long f = 0; f < static_cast<long long>(subs.size()); ++f) {
                const ptrdiff_t base = static_cast<ptrdiff_t>(subs[static_cast<size_t>(f)]);
                for (ptrdiff_t off : offsets) {
                    const size_t newIdx = static_cast<size_t>(base + off);
                    std::uint8_t prev;
                    #pragma omp atomic capture
                    {
                        prev = occ[newIdx];
                        occ[newIdx] = 0;
                    }
                    if (prev == voxel_dilation::kAvailable) {
                        localBuffer.push_back(newIdx);
                    }
                }
            }
        }

        size_t claimed = 0;
        for (const auto& buffer : threadBuffers) claimed += buffer.size();
        nextFrontier.reserve(claimed);
        for (const auto& buffer : threadBuffers) {
            nextFrontier.insert(nextFrontier.end(), buffer.begin(), buffer.end());
        }
#else
        // Upper bound is subs.size() * offsets.size(), but most candidates are
        // already claimed, so cap the reservation instead of pre-allocating
        // hundreds of megabytes for a frontier of millions of voxels.
        nextFrontier.reserve(std::min(subs.size() * offsets.size(),
                                      static_cast<size_t>(4) << 20));
        for (size_t base : subs) {
            const ptrdiff_t b = static_cast<ptrdiff_t>(base);
            for (ptrdiff_t off : offsets) {
                const size_t newIdx = static_cast<size_t>(b + off);
                if (occ[newIdx] != voxel_dilation::kAvailable) continue;  // blocked or claimed
                occ[newIdx] = 0;
                nextFrontier.push_back(newIdx);
            }
        }
#endif

        enlargedList.insert(enlargedList.end(), nextFrontier.begin(), nextFrontier.end());
        frontier.swap(nextFrontier);
    }

    // No trailing "done" here: the caller closes the progress line with the
    // resulting voxel count, exactly as it did for the previous version.

    // Same contract as the previous std::set-based version: ascending, unique.
    std::sort(enlargedList.begin(), enlargedList.end());
    enlargedList.erase(std::unique(enlargedList.begin(), enlargedList.end()), enlargedList.end());
    return enlargedList;
}

} // namespace optirad
