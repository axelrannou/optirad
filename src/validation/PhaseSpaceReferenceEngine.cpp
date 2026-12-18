#include "PhaseSpaceReferenceEngine.hpp"
#include "dose/SiddonRayTracer.hpp"
#include "geometry/Volume.hpp"
#include "utils/DeterministicSum.hpp"
#include "utils/Logger.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace optirad {

std::string PhaseSpaceReferenceEngine::getName() const {
    return "PhaseSpaceReference";
}

void PhaseSpaceReferenceEngine::setBeamSources(
    std::vector<std::shared_ptr<PhaseSpaceBeamSource>> sources) {
    m_sources = std::move(sources);
}

namespace {

// Private-dose-buffer bounds for the deterministic reduction. The block count is a function of the
// particle count and the grid size only, never of the thread count, which is what makes the sum
// bit-reproducible (see utils/DeterministicSum.hpp for the same rule applied to scalars). The
// bounds themselves are declared in the header, where a caller sizing a grid can see them;
// kScoringBufferBudgetBytes caps the buffer COUNT, not the total: a grid larger than the budget
// still gets one buffer, because one is the minimum a merge can have.
int scoringBuffersFor(long long particles, size_t numVoxels) {
    int blocks = std::min(deterministicReductionBlocks(particles), kMaxScoringBuffers);
    const size_t perBuffer = numVoxels * sizeof(double);
    if (perBuffer == 0) return blocks;
    const size_t byBudget = kScoringBufferBudgetBytes / perBuffer;
    return std::max(1, std::min(blocks, static_cast<int>(byBudget)));
}

#ifdef _OPENMP
// omp_set_num_threads writes a process-global ICV, so it is restored on the way out — including
// through a throw from the scoring loop — rather than left set for the rest of the session.
class ScopedThreadCount {
public:
    explicit ScopedThreadCount(int requested) : m_active(requested > 0) {
        if (m_active) {
            m_saved = omp_get_max_threads();
            omp_set_num_threads(requested);
        }
    }
    ~ScopedThreadCount() { if (m_active) omp_set_num_threads(m_saved); }
    ScopedThreadCount(const ScopedThreadCount&) = delete;
    ScopedThreadCount& operator=(const ScopedThreadCount&) = delete;
private:
    bool m_active = false;
    int m_saved = 0;
};
#endif

// ---------------------------------------------------------------------------
// resampleDensityToDoseGrid: CT electron density sampled onto the dose lattice
// ---------------------------------------------------------------------------
// Nearest-neighbour, the same recipe Grid::mapVoxelIndices applies to structure masks (that one
// maps source->target with dedup; this one maps target->source, so only the lookup is shared).
// Water (1.0) when the patient carries no electron-density volume. Out-of-range lookups are
// CLAMPED rather than treated as air: for a grid from Grid::createDoseGrid the dose lattice sits
// inside the CT extent, so a miss is border rounding. A caller-supplied grid that genuinely
// overhangs the CT reads the nearest patient edge instead, which is wrong but visible, whereas
// zero-filling would silently shorten the path. The clamp is done in signed space before the cast —
// casting a negative coordinate to size_t first would wrap it to a huge index and the min() would
// then read the opposite edge of the patient.
//
// The result is in DOSE-buffer order (i + j*nx + k*nx*ny, i.e. DoseMatrix::at), because the scoring
// loop indexes it with a dose index. That is NOT the order the CT/ED buffer is stored in: that one
// is DICOM row-major, the convention stated in full in SlabPhantom::run.
std::vector<double> resampleDensityToDoseGrid(const PatientData& patientData, const Grid& doseGrid) {
    const auto dims = doseGrid.getDimensions();
    const size_t nx = dims[0], ny = dims[1];
    const size_t planeSize = nx * ny;

    std::vector<double> density(doseGrid.getNumVoxels(), 1.0);

    const auto* ed = patientData.getEDVolume();
    if (!ed || ed->size() == 0 || ed->size() != patientData.getGrid().getNumVoxels()) return density;

    const auto& ctGrid = patientData.getGrid();
    const auto ctDims = ctGrid.getDimensions();
    const long long ctNx = static_cast<long long>(ctDims[0]);
    const long long ctNy = static_cast<long long>(ctDims[1]);
    const long long ctNz = static_cast<long long>(ctDims[2]);
    const double* edData = ed->data();

    for (size_t idx = 0; idx < density.size(); ++idx) {
        const size_t k = idx / planeSize;
        const size_t rem = idx % planeSize;
        const size_t j = rem / nx;
        const size_t i = rem % nx;

        const Vec3 lps = doseGrid.voxelToPatient({static_cast<double>(i),
                                                  static_cast<double>(j),
                                                  static_cast<double>(k)});
        const Vec3 ijk = ctGrid.patientToVoxel(lps);
        const long long ci = std::min(ctNx - 1, std::max(0LL, std::llround(ijk[0])));
        const long long cj = std::min(ctNy - 1, std::max(0LL, std::llround(ijk[1])));
        const long long ck = std::min(ctNz - 1, std::max(0LL, std::llround(ijk[2])));

        density[idx] = edData[static_cast<size_t>(ci) * static_cast<size_t>(ctNy) +
                              static_cast<size_t>(cj) +
                              static_cast<size_t>(ck) * static_cast<size_t>(ctNx) *
                              static_cast<size_t>(ctNy)];
    }
    return density;
}

} // namespace

// ---------------------------------------------------------------------------
// calculateDoseDirect: straight-line track-length scoring of the phase space
// ---------------------------------------------------------------------------
DoseMatrix PhaseSpaceReferenceEngine::calculateDoseDirect(
    const Plan& plan,
    const Stf& stf,
    const PatientData& patientData,
    const Grid& doseGrid,
    const std::vector<double>& weights)
{
    (void)stf;   // a phase-space machine has no rays; the beam geometry lives in the sources

    // Both knobs are multipliers or exponents of everything downstream, and a NaN passes the
    // range checks a caller might otherwise rely on (NaN >= 0.0 is false, so a NaN attenuation
    // would silently substitute the generic constant, and a NaN conversion would write an all-NaN
    // matrix). Checked here rather than in the CLI, which is only one of the callers.
    if (!std::isfinite(m_ref.attenuationPerMm) || !std::isfinite(m_ref.conversionToMatrixUnits)) {
        throw std::runtime_error("PhaseSpaceReferenceEngine: attenuationPerMm and"
            " conversionToMatrixUnits must both be finite (got " +
            std::to_string(m_ref.attenuationPerMm) + " and " +
            std::to_string(m_ref.conversionToMatrixUnits) + ")");
    }

    if (m_sources.empty()) {
        throw std::runtime_error("PhaseSpaceReferenceEngine: no beam sources set. Build them "
            "(PhaseSpaceBuilder) and pass them to setBeamSources() first.");
    }
    const auto dims = doseGrid.getDimensions();
    if (dims[0] == 0 || dims[1] == 0 || dims[2] == 0) {
        throw std::runtime_error("PhaseSpaceReferenceEngine: the dose grid has no voxels");
    }

    // Guard: SiddonRayTracer::trace uses dims[axis] and spacing[axis] along LPS axis `axis`, but
    // Grid::patientToVoxel advances index 0 along colDir and index 1 along rowDir, so with the
    // default orientation index 0 runs along LPS y and index 1 along LPS x. Two things break when
    // the in-plane axes are not interchangeable. The clip box is transposed against the bounds check
    // it feeds, so a ray is cut short inside the volume. And the plane enumeration steps by the
    // transposed spacing, so slab widths are wrong even when the physical in-plane extents are
    // equal — which is why the spacing check below is not redundant with the extent check. The flat
    // index is re-encoded further down, which fixes the ORDER but neither of those, so an in-plane
    // mismatch has to be refused outright rather than scored.
    //
    // dims[2]/spacing[2] are not part of this: index 2 advances along sliceDir, which is LPS z for
    // the orientation accepted here, so a dose grid whose z extent or z spacing differs from the
    // in-plane axes — which is every real CT — is fine. Blast radius on shipped data is in
    // docs/dose.md.
    //
    // This is a detector for a defect in SiddonRayTracer::trace, not a property of the physics. It
    // must be DELETED when that tracer is fixed, not kept as belt-and-braces: left in place it
    // permanently disqualifies legitimate anisotropic-in-plane dose grids.
    if (dims[0] != dims[1]) {
        throw std::runtime_error("PhaseSpaceReferenceEngine: the dose grid is " +
            std::to_string(dims[0]) + "x" + std::to_string(dims[1]) + " in plane. SiddonRayTracer::trace"
            " clips the ray with the in-plane extents transposed against the voxel bounds it checks,"
            " which silently truncates the scored path; this scorer refuses to return a short number."
            " Use a dose grid with equal in-plane dimensions.");
    }
    const auto spacing = doseGrid.getSpacing();
    if (spacing[0] != spacing[1]) {
        throw std::runtime_error("PhaseSpaceReferenceEngine: the dose grid has anisotropic in-plane"
            " spacing (" + std::to_string(spacing[0]) + " x " + std::to_string(spacing[1]) +
            " mm). SiddonRayTracer::trace enumerates and clips the ray planes with the in-plane"
            " spacings transposed against the voxel bounds it checks, which silently truncates the"
            " scored path even when the physical in-plane extents are equal. Score with an"
            " isotropic in-plane dose resolution.");
    }
    const auto orientation = doseGrid.getImageOrientation();
    static constexpr std::array<double, 6> kDefaultOrientation = {1, 0, 0, 0, 1, 0};
    if (orientation != kDefaultOrientation) {
        throw std::runtime_error("PhaseSpaceReferenceEngine: the dose grid carries a non-default"
            " image orientation. The in-plane axis mapping SiddonRayTracer::trace relies on is only"
            " the one this scorer guards against above; anything else fails closed rather than"
            " being guessed.");
    }

    const size_t numBeams = m_sources.size();
    std::vector<double> beamWeights(numBeams, 1.0);
    if (!weights.empty()) {
        if (weights.size() != numBeams) {
            throw std::runtime_error("PhaseSpaceReferenceEngine: " + std::to_string(numBeams) +
                " beam sources but " + std::to_string(weights.size()) +
                " weights; pass one weight per beam, or an empty vector for unit weights");
        }
        for (size_t bi = 0; bi < numBeams; ++bi) {
            if (!(weights[bi] >= 0.0) || !std::isfinite(weights[bi])) {
                throw std::runtime_error("PhaseSpaceReferenceEngine: beam " + std::to_string(bi) +
                    " has weight " + std::to_string(weights[bi]) +
                    "; a negative or non-finite weight is a caller error, not a zero-MU beam");
            }
        }
        beamWeights = weights;
    }

    const auto& machine = plan.getMachine();
    // Same density contract as PencilBeamEngine::initDoseCalc: the machine's HU->RED curve is what
    // this calculation scores on, and the two engines must not disagree about it.
    patientData.applyElectronDensityCurve(machine.getData().huToRed);
    if (patientData.hasValidCT() && !patientData.getEDVolume()) {
        Logger::warn("PhaseSpaceReferenceEngine: this patient has a CT but no electron-density "
            "volume, so path attenuation is calculated as water (radiological depth = geometric "
            "depth) with no density contrast anywhere.");
    }

    const double mu = m_ref.attenuationPerMm >= 0.0 ? m_ref.attenuationPerMm
                                                    : kGenericSixMvAttenuationPerMm;
    const double voxelVolumeMm3 = spacing[0] * spacing[1] * spacing[2];
    if (!(voxelVolumeMm3 > 0.0)) {
        throw std::runtime_error("PhaseSpaceReferenceEngine: the dose grid has non-positive spacing");
    }

    const size_t nx = dims[0], ny = dims[1];
    const size_t planeSize = nx * ny;

    // A track is scored as the segment from the particle's recorded position to
    // `position + direction * reach`, and SiddonRayTracer::trace clips that segment to the volume,
    // so `reach` only has to be long enough to get past the far side of the grid. By the triangle
    // inequality any grid point q satisfies |q - s| <= |c - s| + R for source s, grid centre c and
    // circumradius R, and halfDiagonalMm is exactly R, so |c - s| + halfDiagonalMm reaches every
    // point of the grid from every source with no slack term.
    const Vec3 gridCentre = doseGrid.voxelToPatient(
        {0.5 * static_cast<double>(nx - 1), 0.5 * static_cast<double>(ny - 1),
         0.5 * static_cast<double>(dims[2] - 1)});
    const double halfDiagonalMm = 0.5 * std::sqrt(
        spacing[0] * spacing[0] * dims[0] * dims[0] +
        spacing[1] * spacing[1] * dims[1] * dims[1] +
        spacing[2] * spacing[2] * dims[2] * dims[2]);

    Logger::info("PhaseSpaceReferenceEngine: reference scorer, not a treatment engine - see"
        " docs/dose.md for the full list of what it does not model. Output is the track-length"
        " energy-fluence integral in MeV/mm^2 times the caller's conversion factor" +
        std::string(m_ref.conversionToMatrixUnits == 1.0
            ? " (1.0: the matrix holds energy fluence, NOT dose)"
            : " (" + std::to_string(m_ref.conversionToMatrixUnits) + ")") +
        ". Attenuation coefficient " + std::to_string(mu) + " 1/mm" +
        std::string(m_ref.attenuationPerMm >= 0.0
            ? " (caller-supplied)"
            : " (generic 6 MV approximation, not this machine's)") + ".");

    DoseMatrix dose;
    dose.setGrid(doseGrid);
    dose.allocate();

    // Grid::updateMatricesIfNeeded mutates a mutable cache behind a non-atomic dirty flag, so the
    // first voxelToPatient/patientToVoxel on a Grid must not be concurrent. Pre-warm both grids
    // before anything that could run in parallel (the resample below and the scoring loop), as
    // PlanAnalysis::computeStats does.
    doseGrid.getRowDirection();
    doseGrid.getColumnDirection();
    doseGrid.getSliceDirection();
    patientData.getGrid().getRowDirection();
    patientData.getGrid().getColumnDirection();
    patientData.getGrid().getSliceDirection();

    const std::vector<double> density = resampleDensityToDoseGrid(patientData, doseGrid);

    const size_t numVoxels = doseGrid.getNumVoxels();
    int64_t totalParticles = 0;
    for (const auto& source : m_sources) {
        if (source && source->isBuilt()) totalParticles += static_cast<int64_t>(source->getData().size());
    }
    const int numBuffers = scoringBuffersFor(totalParticles, numVoxels);

#ifdef _OPENMP
    const ScopedThreadCount threadScope(m_options.numThreads);
#endif

    // Bit-reproducible accumulation. The alternative - one shared dose buffer with `omp atomic` -
    // makes the addition order depend on thread scheduling, and a yardstick whose bits move cannot
    // anchor a regression, which is this engine's whole purpose. So each scoring block owns a
    // private dose buffer and the blocks are merged in fixed (voxel, block) index order. The cost
    // is numBuffers dose-sized buffers; kMaxScoringBuffers and a byte budget cap that COUNT, not
    // the total, so a grid bigger than the budget still gets one oversized buffer.
    std::vector<std::vector<double>> buffers(static_cast<size_t>(numBuffers),
                                             std::vector<double>(numVoxels, 0.0));
    // Padded to a cache line: the per-block track counts are written by different threads and
    // would otherwise share one line.
    struct BlockCount {
        int64_t value = 0;
        char pad[64 - sizeof(int64_t)];
    };
    std::vector<BlockCount> scoredPerBuffer(static_cast<size_t>(numBuffers));

    const auto start = std::chrono::steady_clock::now();

    for (size_t bi = 0; bi < numBeams; ++bi) {
        const auto& source = m_sources[bi];
        if (!source) {
            Logger::warn("PhaseSpaceReferenceEngine: beam " + std::to_string(bi) +
                " has no source object; it contributes nothing to the scored matrix.");
            continue;
        }
        if (m_cancelFlag && m_cancelFlag->load()) {
            // Thrown rather than returning the partial merge: PencilBeamEngine breaks out and
            // returns a partial matrix, which is fine for an interactive cancel, but this engine's
            // stated purpose is anchoring a regression, and a silently partial matrix is the exact
            // failure mode a regression anchor must not have.
            throw std::runtime_error("PhaseSpaceReferenceEngine: cancelled by user after " +
                std::to_string(bi) + " of " + std::to_string(numBeams) +
                " beams; no partial matrix is returned.");
        }
        if (m_progressCallback) {
            m_progressCallback(static_cast<int>(bi), static_cast<int>(numBeams),
                "Beam " + std::to_string(bi + 1) + "/" + std::to_string(numBeams));
        }

        if (!source->isBuilt()) {
            throw std::runtime_error("PhaseSpaceReferenceEngine: beam " + std::to_string(bi) +
                " source has not been built");
        }

        const double beamWeight = beamWeights[bi];
        if (beamWeight == 0.0) {
            Logger::info("PhaseSpaceReferenceEngine: beam " + std::to_string(bi) +
                " has weight 0 and is not scored.");
            continue;
        }

        const Vec3& sourcePos = source->getSourcePosition();
        const double toCentre = std::sqrt(std::pow(gridCentre[0] - sourcePos[0], 2) +
                                         std::pow(gridCentre[1] - sourcePos[1], 2) +
                                         std::pow(gridCentre[2] - sourcePos[2], 2));
        const double reachMm = toCentre + halfDiagonalMm;

        // Scored from a const reference: the source keeps its full record set and no copy is made
        // just to drop the records that are not photons.
        const PhaseSpaceData& data = source->getData();
        const std::vector<Particle>& particles = data.particles();
        const int64_t numParticles = static_cast<int64_t>(particles.size());
        const int64_t numPhotons = static_cast<int64_t>(std::count_if(
            particles.begin(), particles.end(), [](const Particle& p) {
                return p.type == ParticleType::Photon;
            }));
        Logger::debug("PhaseSpaceReferenceEngine: beam " + std::to_string(bi) + " holds " +
            std::to_string(numPhotons) + " / " + std::to_string(numParticles) + " photons");

        const int64_t perBuffer = (numParticles + numBuffers - 1) / numBuffers;

        // Track-length estimator: a crossing of length dl through a voxel of volume V contributes
        // dl/V to the scalar fluence averaged over that voxel, and E*dl/V to the energy fluence.
        // The exponential uses the water-equivalent path length accumulated from the particle's own
        // recorded position, evaluated at the segment midpoint (SiddonRayTracer's own rule).
        #pragma omp parallel for schedule(static)
        for (int buf = 0; buf < numBuffers; ++buf) {
            std::vector<double>& out = buffers[static_cast<size_t>(buf)];
            const int64_t first = static_cast<int64_t>(buf) * perBuffer;
            const int64_t last = std::min(first + perBuffer, numParticles);
            for (int64_t pi = first; pi < last; ++pi) {
                const Particle& p = particles[static_cast<size_t>(pi)];
                // Photons only; what the rest of the record set would need is in docs/dose.md.
                if (p.type != ParticleType::Photon) continue;
                if (!(p.energy > 0.0)) continue;
                ++scoredPerBuffer[static_cast<size_t>(buf)].value;
                const double wE = beamWeight * p.weight * p.energy *
                                  m_ref.conversionToMatrixUnits;

                const Vec3& pos = p.position;
                const Vec3 end = {pos[0] + p.direction[0] * reachMm,
                                  pos[1] + p.direction[1] * reachMm,
                                  pos[2] + p.direction[2] * reachMm};
                // No density argument: the tracer indexes a density buffer with its own flat order,
                // which is not the order `density` is stored in. The voxel density is looked up
                // below, from the index re-encoded into dose order.
                const RayTraceResult trace = SiddonRayTracer::trace(pos, end, doseGrid, nullptr);

                double cumRadDepth = 0.0;
                for (size_t s = 0; s < trace.voxelIndices.size(); ++s) {
                    // The tracer names voxels `ix * ny + iy + iz * nx * ny` (DICOM row-major), while
                    // the dose buffer is `ix + iy * nx + iz * nx * ny` (DoseMatrix::at). The two
                    // agree only on a square in-plane grid, which the guard above enforces; the
                    // decode/re-encode keeps this correct for whatever the tracer emits.
                    const size_t traced = trace.voxelIndices[s];
                    const size_t iz = traced / planeSize;
                    const size_t rem = traced % planeSize;
                    const size_t doseIdx = (rem / ny) + (rem % ny) * nx + iz * planeSize;

                    const double len = trace.intersectionLengths[s];
                    const double rho = density[doseIdx];
                    const double midDepth = cumRadDepth + 0.5 * len * rho;
                    cumRadDepth += len * rho;
                    out[doseIdx] += wE * std::exp(-mu * midDepth) * len / voxelVolumeMm3;
                }
            }
        }
    }

    double* out = dose.data();
    for (size_t v = 0; v < numVoxels; ++v) {
        double sum = 0.0;
        for (int b = 0; b < numBuffers; ++b) {
            sum += buffers[static_cast<size_t>(b)][v];
        }
        out[v] = sum;
    }
    int64_t scored = 0;
    for (int b = 0; b < numBuffers; ++b) scored += scoredPerBuffer[static_cast<size_t>(b)].value;

    if (m_progressCallback) {
        m_progressCallback(static_cast<int>(numBeams), static_cast<int>(numBeams), "Done");
    }
    Logger::info("PhaseSpaceReferenceEngine: scored " + std::to_string(scored) +
        " photon tracks in " + std::to_string(
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count()) + "s");
    return dose;
}

} // namespace optirad
