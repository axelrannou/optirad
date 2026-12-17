#include "PatientData.hpp"
#include "utils/Logger.hpp"
#include "geometry/Structure.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <set>

namespace optirad {

std::optional<std::array<double, 3>> PatientData::computeTargetIsocenter() const {
    if (!m_ctVolume || !m_structures) return std::nullopt;

    const auto& grid = m_ctVolume->getGrid();
    const auto dims = grid.getDimensions();
    if (dims[0] == 0 || dims[1] == 0 || dims[2] == 0) return std::nullopt;

    // Deduplicated target voxels (a voxel shared by several PTV/GTV/CTV counts once).
    std::set<size_t> targetVoxels;
    for (size_t s = 0; s < m_structures->getCount(); ++s) {
        const auto* st = m_structures->getStructure(s);
        if (!st) continue;
        const auto& type = st->getType();
        if (type == "PTV" || type == "GTV" || type == "CTV") {
            const auto& voxels = st->getVoxelIndices();
            targetVoxels.insert(voxels.begin(), voxels.end());
        }
    }
    if (targetVoxels.empty()) return std::nullopt;

    double sumX = 0.0, sumY = 0.0, sumZ = 0.0;
    for (const size_t idx : targetVoxels) {
        // Column-major linear index (dims = [rows, cols, slices]): i = row, j = col, k = slice.
        const size_t k = idx / (dims[0] * dims[1]);
        const size_t j = (idx % (dims[0] * dims[1])) / dims[0];
        const size_t i = idx % dims[0];
        const Vec3 w = grid.voxelToPatient(
            {static_cast<double>(i), static_cast<double>(j), static_cast<double>(k)});
        sumX += w[0];
        sumY += w[1];
        sumZ += w[2];
    }

    const double n = static_cast<double>(targetVoxels.size());
    return std::array<double, 3>{sumX / n, sumY / n, sumZ / n};
}

std::optional<std::array<double, 3>> PatientData::getIsocenter() const {
    // Imported RTPLAN isocenter takes precedence and is not cached (it changes with the plan).
    if (hasImportedPlan()) {
        if (const auto iso = m_importedPlan->isocenter()) return iso;
    }

    if (!m_isocenterCache) m_isocenterCache = computeTargetIsocenter();
    return m_isocenterCache;
}

// The codebase's HU->RED curve, in one place. Piecewise linear through five knots, clamped at both
// ends, monotone non-decreasing, continuous and strictly positive.
//
// The two interior knots are not free parameters: HU is defined from the linear attenuation
// relative to water, so mass density - and hence RED - is linear in HU for low-Z tissue, and both
// -700 -> 0.300 and 100 -> 1.100 sit on that physical ramp. They are knots, not evaluations of
// 1 + HU/1000; the arithmetic difference matters and is stated in docs/core.md. Only the ends depart
// from the ramp, each for a stated reason: the air floor must be strictly positive, and the bone
// segment must terminate rather than extrapolate. Knot-by-knot rationale and the table are in
// docs/core.md ("HU -> Electron Density Conversion"); guarded by tests/core/test_hu_to_ed.cpp.
double PatientData::relativeElectronDensity(int hu) {
    static constexpr int kNumKnots = 5;
    static constexpr std::array<int, kNumKnots> kKnotHu = {
        -1000, -700, 0, 100, 1000};
    static constexpr std::array<double, kNumKnots> kKnotEd = {
        0.001, 0.300, 1.000, 1.100, 1.400};

    int seg = 0;   // segment [kKnotHu[seg], kKnotHu[seg+1]] containing (or bounding) hu
    while (seg + 2 < kNumKnots && hu >= kKnotHu[seg + 1]) ++seg;
    const int h0 = kKnotHu[seg];
    const int h1 = kKnotHu[seg + 1];
    const double e0 = kKnotEd[seg];
    const double e1 = kKnotEd[seg + 1];
    if (hu <= h0) return e0;   // air floor below the first knot
    if (hu >= h1) return e1;   // bone cap above the last knot (seg is the final segment here)
    return e0 + (e1 - e0) * (static_cast<double>(hu) - h0) / (h1 - h0);
}

void PatientData::convertHUtoED() {
    if (!m_ctVolume) return;
    
    const auto& grid = m_ctVolume->getGrid();
    m_edVolume = std::make_unique<Volume<double>>();
    m_edVolume->setGrid(grid);
    m_edVolume->allocate();
    
    // Check that both data arrays are allocated
    if (!m_ctVolume->data() || !m_edVolume->data()) {
        Logger::error("convertHUtoED: CT or ED volume data not allocated");
        return;
    }
    
    // Piecewise-linear CT-HU -> relative electron density (RED) HLUT. The curve and the reason each
    // knot sits where it does live in PatientData::relativeElectronDensity(); this is the evaluation
    // machinery only.
    //
    // It is evaluated through a per-HU lookup table (one entry per int16_t value, 512 KiB) so the
    // per-voxel loop is a single load with no branches, allocations or function calls - this runs
    // over CTs of up to ~35M voxels. The table is filled from relativeElectronDensity(), so the
    // engine and every caller of that query cannot drift apart.
    //
    // WARNING: lutReady's initializer is what FILLS lut. Never read lut before lutReady is
    // initialized, and do not reorder these two declarations or move lut reads into a helper
    // that does not first touch lutReady - the ordering below is the only thing that makes the
    // thread-safe-static-init happens-before edge cover the table. As written it is correct:
    // lut is constant-initialized (value-init to zeros, .bss), the fill runs exactly once
    // inside lutReady's dynamic initializer, and the only reader (the voxel loop below) is
    // sequenced after both declarations.
    static std::array<double, 65536> lut{};
    static const bool lutReady = [] {
        for (size_t idx = 0; idx < lut.size(); ++idx)
            lut[idx] = relativeElectronDensity(static_cast<int>(idx) - 32768);
        return true;
    }();
    static_cast<void>(lutReady);

    const int16_t* huData = m_ctVolume->data();
    double* edData = m_edVolume->data();
    const size_t numVoxels = m_ctVolume->size();

#ifdef _OPENMP
    #pragma omp parallel for if(numVoxels > 100000)
#endif
    for (size_t i = 0; i < numVoxels; ++i) {
        edData[i] = lut[static_cast<size_t>(static_cast<int>(huData[i]) + 32768)];
    }
}

} // namespace optirad
