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

// The codebase's HU->RED curve is HuToRedCurve; this is the shipped instance's single-HU query, and
// the entry point everything outside the engine uses (the slab harness, tests). It delegates rather
// than carrying its own knots so the table below and every caller cannot drift apart.
double PatientData::relativeElectronDensity(int hu) {
    return HuToRedCurve::defaultCurve().eval(hu);
}

namespace {

// One pass over CT HU values into electron density.
//
// It is evaluated through a per-HU lookup table (one entry per int16_t value, 512 KiB) so the
// per-voxel loop is a single load with no branches, allocations or function calls - this runs over
// CTs of up to ~35M voxels. The table is filled from the curve's own eval(), so the engine and
// every caller of relativeElectronDensity() cannot drift apart.
//
// WARNING: defaultLutReady's initializer is what FILLS defaultLut. Never read defaultLut before
// defaultLutReady is initialized, and do not reorder these two declarations or move defaultLut
// reads into a helper that does not first touch defaultLutReady - the ordering below is the only
// thing that makes the thread-safe-static-init happens-before edge cover the table. As written it
// is correct: defaultLut is constant-initialized (value-init to zeros, .bss), the fill runs exactly
// once inside defaultLutReady's dynamic initializer, and the only reader (the voxel loop below) is
// sequenced after both declarations.
//
// A machine-supplied curve (docs/io.md, "Density curve") gets a table built for this call and
// dropped when it ends. Deliberately not a second function-static: keyed on the curve's contents it
// would be an unbounded cache, and keyed on anything less it would let two machines share a table
// neither of them describes. The fill is 65,536 evaluations, negligible next to the pass it feeds.
void fillElectronDensity(const int16_t* huData, double* edData, size_t numVoxels,
                         const HuToRedCurve& curve) {
    static std::array<double, 65536> defaultLut{};
    static const bool defaultLutReady = [] {
        for (size_t idx = 0; idx < defaultLut.size(); ++idx)
            defaultLut[idx] = HuToRedCurve::defaultCurve().eval(static_cast<int>(idx) - 32768);
        return true;
    }();
    static_cast<void>(defaultLutReady);

    const double* lut = defaultLut.data();
    std::vector<double> customLut;
    if (!(curve == HuToRedCurve::defaultCurve())) {
        customLut.resize(defaultLut.size());
        for (size_t idx = 0; idx < customLut.size(); ++idx)
            customLut[idx] = curve.eval(static_cast<int>(idx) - 32768);
        lut = customLut.data();
    }

#ifdef _OPENMP
    #pragma omp parallel for if(numVoxels > 100000)
#endif
    for (size_t i = 0; i < numVoxels; ++i) {
        edData[i] = lut[static_cast<size_t>(static_cast<int>(huData[i]) + 32768)];
    }
}

// True when two grids lay their voxels out identically. Grid has no operator== (its mutable
// direction-matrix cache makes a defaulted one wrong to write), and voxel-count equality is not the
// same question: different dimension splits of one voxel count share a count and not a layout.
bool sameLayout(const Grid& a, const Grid& b) {
    return a.getDimensions() == b.getDimensions() &&
           a.getSpacing() == b.getSpacing() &&
           a.getOrigin() == b.getOrigin();
}

} // namespace

void PatientData::convertHUtoED(const HuToRedCurve& curve) {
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

    fillElectronDensity(m_ctVolume->data(), m_edVolume->data(), m_ctVolume->size(), curve);
    m_edCurve = curve;
}

void PatientData::applyElectronDensityCurve(const HuToRedCurve& curve) const {
    if (!m_edVolume || !m_ctVolume) return;
    if (curve == m_edCurve) return;

    // Reachable only when convertHUtoED()'s own allocation check already failed and logged.
    const int16_t* huData = m_ctVolume->data();
    double* edData = m_edVolume->data();
    if (!huData || !edData) {
        Logger::warn("applyElectronDensityCurve: skipped the machine's HU->RED curve (" +
                     std::to_string(curve.knots().size()) + " knots) - the CT or ED buffer is not allocated");
        return;
    }
    // The refill writes CT voxel i into ED voxel i, so it is only correct while both indices name
    // the same voxel: hence the grids, not their voxel counts (see sameLayout()). Unreachable by
    // construction - convertHUtoED() copies the CT's grid into the ED volume and setCTVolume() drops
    // the result - unless a caller re-grids either volume in place through the mutable accessors.
    if (!sameLayout(m_ctVolume->getGrid(), m_edVolume->getGrid())) {
        Logger::warn("applyElectronDensityCurve: skipped the machine's HU->RED curve (" +
                     std::to_string(curve.knots().size()) + " knots) - the ED volume's grid is not the CT's");
        return;
    }

    // Refilled in place, not reallocated: the grid and every pointer into the buffer survive.
    Logger::info("Re-converting CT to electron density for the machine's HU->RED curve (" +
                 std::to_string(curve.knots().size()) + " knots; generic, uncalibrated)");
    fillElectronDensity(huData, edData, m_ctVolume->size(), curve);
    m_edCurve = curve;
}

} // namespace optirad
