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
    
    // Piecewise-linear CT-HU -> relative electron density (RED) HLUT.
    //
    // This is a deliberately NARROW fix to the previous mapping, not a re-calibration. The
    // old map's lung/fat/soft-tissue segments (ED = 1 + HU/1000 below water, 1 + 0.001*HU up
    // to HU 100) reproduce the physical density scaling (HU is itself defined from the linear
    // attenuation relative to water, so mass density - and hence RED - is linear in HU for
    // low-Z tissue) and were validated against vendor doses on patient data. They are kept
    // unchanged to within floating-point rounding (the LUT interpolation differs from the old
    // branch arithmetic by at most ~2 ULP). Only two regions were physically wrong and are
    // corrected here:
    //
    //   -1000 -> 0.001   air floor. The old map gave ED exactly 0.0 below HU -1000, making air
    //                     invisible to ray tracing. Physical RED of air is ~0.0012; 0.001 is
    //                     used as the floor. From -1000 to -700 the mapping follows the old
    //                     1 + HU/1000 density ramp (0.001 -> 0.300), so near-air voxels keep
    //                     their physical density instead of jumping to a lung value.
    //    -700 -> 0.300   lung (ICRU-46 lung RED ~0.295; matches the old map to rounding here).
    //       0 -> 1.000   water, pinned exactly (golden water-phantom anchors depend on it).
    //     100 -> 1.100   soft tissue, upper end of the old 0...100 segment, kept to rounding.
    //    1000 -> 1.400   cortical bone. The old map extrapolated a 0.0005/HU slope without
    //                     limit: RED 1.55 at HU 1000 and ~17.4 at the int16 maximum, both far
    //                     above any physical tissue. Schneider W, Pedroni E and Lomax A,
    //                     "The calibration of CT Hounsfield units for radiotherapy treatment
    //                     planning", Phys. Med. Biol. 41(1):111-124 (1996) places cortical
    //                     bone at RED ~1.25-1.40 (ICRU-46 compositions); the bone segment now
    //                     runs linearly from 1.100 (HU 100) to 1.400 (HU 1000) and is CLAMPED
    //                     above HU 1000 - no open-ended extrapolation.
    //
    // The mapping is monotone non-decreasing, continuous, strictly positive, and clamped at
    // both ends. It is evaluated through a per-HU lookup table (one entry per int16_t value,
    // 512 KiB) so the per-voxel loop is a single load with no branches, allocations or
    // function calls - this runs over CTs of up to ~35M voxels.
    static constexpr int kNumKnots = 5;
    static constexpr std::array<int, kNumKnots> kKnotHu = {
        -1000, -700, 0, 100, 1000};
    static constexpr std::array<double, kNumKnots> kKnotEd = {
        0.001, 0.300, 1.000, 1.100, 1.400};

    // LUT indexed by HU + 32768 over the full int16_t domain, so the per-voxel index needs no
    // clamping branch. Below the first knot the air floor applies, above the last knot the bone
    // cap; between knots, linear interpolation. Walking the knots with a sliding window keeps
    // the fill O(65536 + knots). The table is filled in place (no 512 KiB stack temporary or
    // return-by-value copy).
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
        size_t seg = 0;   // current segment [kKnotHu[seg], kKnotHu[seg+1]]
        for (size_t idx = 0; idx < lut.size(); ++idx) {
            const int hu = static_cast<int>(idx) - 32768;
            while (seg + 2 < kNumKnots && hu >= kKnotHu[seg + 1]) ++seg;
            const int h0 = kKnotHu[seg];
            const int h1 = kKnotHu[seg + 1];
            const double e0 = kKnotEd[seg];
            const double e1 = kKnotEd[seg + 1];
            if (hu <= h0) {
                lut[idx] = e0;   // floor below the first knot
            } else if (hu >= h1) {
                lut[idx] = e1;   // cap above the last knot (seg is the final segment here)
            } else {
                lut[idx] = e0 + (e1 - e0) * (static_cast<double>(hu) - h0) / (h1 - h0);
            }
        }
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
