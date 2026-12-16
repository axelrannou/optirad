#include "PlanAnalysis.hpp"
#include "utils/Logger.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <mutex>
#include <numeric>
#include <set>
#include <cmath>
#include <iomanip>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace optirad {

double PlanAnalysis::computeDx(const std::vector<double>& sortedDoses, double percentile) {
    if (sortedDoses.empty()) return 0.0;
    size_t N = sortedDoses.size();
    if (N == 1) return sortedDoses[0];
    // Dx% = dose such that x% of the volume receives at least that dose.
    // Use linear interpolation between ranks (matches MATLAB prctile / numpy percentile).
    double pos = (1.0 - percentile / 100.0) * static_cast<double>(N - 1);
    size_t lo = static_cast<size_t>(pos);
    if (lo >= N - 1) return sortedDoses[N - 1];
    double frac = pos - static_cast<double>(lo);
    return sortedDoses[lo] + frac * (sortedDoses[lo + 1] - sortedDoses[lo]);
}

double PlanAnalysis::computeVx(const std::vector<double>& sortedDoses, double doseThreshold) {
    if (sortedDoses.empty()) return 0.0;
    // VxGy = percentage of volume receiving >= x Gy
    // Use lower_bound on sorted ascending array
    auto it = std::lower_bound(sortedDoses.begin(), sortedDoses.end(), doseThreshold);
    size_t countAbove = sortedDoses.end() - it;
    return 100.0 * static_cast<double>(countAbove) / sortedDoses.size();
}

namespace {

/// Isodose levels of the gradient-index family, as INTEGER tenths of the prescription:
/// 10/10 (reference), 9/10 … 2/10. Index 0 is the reference isodose and index 5 is 50 %,
/// which R50 and the dose gradient score also need, so one counting pass serves all of them.
///
/// The levels are integers on purpose — see `isoThreshold` for why the fraction form was wrong.
constexpr size_t kNumIsoLevels = 9;
constexpr int kIsoLevelTenths[kNumIsoLevels] = {10, 9, 8, 7, 6, 5, 4, 3, 2};

/// Dose threshold of isodose level `k`: `prescribedDose · k / 10`, formed with the integer level
/// last so that the multiplication by `k` is exact and only the division by 10 rounds.
///
/// WHY THIS IS NOT `(k/10.0) · prescribedDose`. The fraction 0.8 is not representable, so
/// `0.8 · 63.0` comes out `50.400000000000006` — one ulp ABOVE the level — while the dose value a
/// vendor actually stores for that level is `5040 · DoseGridScaling = 5040 · 0.01 = 50.4` exactly.
/// `50.4 >= 50.400000000000006` is false, so a voxel sitting exactly on the 80 % isodose fails `>=`
/// and is dropped from V_RI, V_TV,RI and V_PI. At rx = 63 Gy — the Burdenko cohort's own
/// prescription — the fraction form's threshold differs from the integer form's at four of the nine
/// levels (0.8, 0.7, 0.4, 0.2), and the error is NOT one-directional: 0.8/0.4/0.2 land one ulp HIGH
/// (dropping voxels that are exactly on the level) while 0.7 lands one ulp LOW — `44.099999999999994`
/// against a level of `44.1` — which ADMITS voxels strictly below the level that belong to no shell.
///
/// IMPACT: a latent-bug fix, not a value-changing one. On every plan on disk no reported
/// index moves — the cohort measurement, the ulp residuals against both named references,
/// the rejected tolerance-band alternative and the cGy-exact alternative are all in
/// docs/core.md, "Isodose threshold rounding" (which carries the regeneration commands).
inline double isoThreshold(int k, double prescribedDose) {
    // k == 10 IS the prescription: return it unchanged. The reference isodose must be the
    // prescription itself, not an approximation of it. Defensive, not load-bearing for any
    // cohort on disk — see docs/core.md, "Isodose threshold rounding". Pinned by
    // `PlanQualityIndices.ReferenceIsodoseIsThePrescriptionItself`.
    if (k == 10) return prescribedDose;
    return prescribedDose * static_cast<double>(k) / 10.0;
}

/// Number of dose-grid voxels at or above each isodose level (fraction × prescribedDose).
///
/// The accumulators are integers, not doubles: an OpenMP reduction over doubles is
/// order-dependent and would make the reported isodose volumes vary run to run. Integer
/// addition is associative and commutative, so the result is bit-identical for any thread
/// schedule (and for a sequential build, where the pragma is simply ignored).
std::array<size_t, kNumIsoLevels> countIsoLevels(const double* doseData, size_t doseSize,
                                                 double prescribedDose) {
    std::array<double, kNumIsoLevels> thresholds{};
    for (size_t k = 0; k < kNumIsoLevels; ++k)
        thresholds[k] = isoThreshold(kIsoLevelTenths[k], prescribedDose);

    // Chunk-local integer counts combined serially after the parallel region; OpenMP has
    // no reduction clause for std::array. See the integer-accumulator note above.
    std::array<size_t, kNumIsoLevels> counts{};
    #pragma omp parallel
    {
        std::array<size_t, kNumIsoLevels> local{};
        #pragma omp for schedule(static) nowait
        for (size_t i = 0; i < doseSize; ++i) {
            for (size_t k = 0; k < kNumIsoLevels; ++k) {
                if (doseData[i] >= thresholds[k]) ++local[k];
            }
        }
        #pragma omp critical(optiradIsoCounts)
        for (size_t k = 0; k < kNumIsoLevels; ++k) counts[k] += local[k];
    }
    return counts;
}

/// Volume of one voxel of `grid` in cm³. Spacing is per-axis (mm); nothing assumes isotropy.
double voxelVolumeCm3(const Grid& grid) {
    const Vec3 sp = grid.getSpacing();
    return std::abs(sp[0] * sp[1] * sp[2]) / 1000.0;
}

/// Whether the resample fast path's fallbacks should be reported. Opt-in via the environment
/// (`OPTIRAD_LOG_RESCALE_FALLBACK=1`), same convention as `OPTIRAD_FULL_PRECISION` in the CLI.
///
/// WHY NOT `Logger::debug`: `Logger::debug` is inert in EVERY build configuration in this
/// tree — it is gated on DEBUG, which no CMakeLists.txt or .cmake defines (even
/// -DCMAKE_BUILD_TYPE=Debug adds only -g). A debug-level log here would be unobservable.
/// Full derivation: docs/core.md, "Volume conventions".
///
/// WHY ONCE PER REASON: the resample runs once per target inside an OpenMP region over structures,
/// so an unthrottled log would print per-target noise on every plan that declines. One line per
/// distinct reason is enough to answer "did the fast path actually run, and if not, why".
/// Thread-safe: the flag is a function-local static (initialised once by the standard) and the
/// once-per-reason set is guarded.
bool resampleFallbackLoggingEnabled() {
    static const bool enabled = [] {
        const char* v = std::getenv("OPTIRAD_LOG_RESCALE_FALLBACK");
        return v && v[0] == '1' && v[1] == '\0';
    }();
    return enabled;
}

/// Reports a fast-path decline once per distinct `category`. `detail` is printed but not deduped on,
/// so the numbers can differ per target while the plan still yields at most one line per reason.
/// Never changes a number: both branches of the resample are exact and agree voxel for voxel, so
/// this only says which one ran.
void logResampleFallback(const char* category, const std::string& detail = {}) {
    if (!resampleFallbackLoggingEnabled()) return;
    static std::mutex onceMutex;
    static std::set<std::string> reported;
    std::lock_guard<std::mutex> lock(onceMutex);
    if (!reported.insert(category).second) return;
    Logger::info(std::string("PlanAnalysis: resample fast path declined (") + category +
                 (detail.empty() ? ")" : ": " + detail + ")"));
}

/// Provenance of an external/body structure.
///
/// BodyContourGenerator is the only production code that marks a structure pre-rasterised
/// (Structure::setPreRasterized): it writes the mask voxel indices directly, while RTSTRUCT
/// contours are rasterised later and leave the flag false. A pre-rasterised EXTERNAL is
/// therefore the auto-generated BODY, whose flood-fill closes internal cavities (lung air,
/// airways, sinuses) into the body envelope.
///
/// The validation phantoms (WaterPhantom, SlabPhantom) also pre-rasterise their synthetic body;
/// they carry no RTSTRUCT at all, so labelling them "generated-body" is accurate — their envelope
/// is constructed, not imported.
std::string bodySourceOf(const Structure& structure) {
    return structure.isPreRasterized() ? "generated-body" : "imported-external";
}

/// Inclusive dose-index range `[lo, hi]` along ONE axis that a masked CT index claims.
/// `lo > hi` means the CT index is unreachable on the dose lattice. The sentinels are the widest
/// possible inverted interval, so a min/max fold of real ranges cannot be corrupted by them.
struct AxisRange {
    int32_t lo = INT32_MAX;
    int32_t hi = INT32_MIN;
    bool empty() const { return lo > hi; }
};

/// One axis of the CT→dose nearest-neighbour map, addressed by axis index so the three axes can be
/// handled by one loop.
///
/// Only valid for the axis-aligned orientation `resampleTargetMaskOntoDoseGrid` accepts: there the
/// direction matrices are permutation matrices, so component `a` of the map depends on dose
/// component `a` alone, and probing with zeros in the other two components is bit-identical to the
/// full three-dimensional call. For any other orientation the map does not factorise and the caller
/// must not use this at all.
struct AxisPreimage {
    const Grid* ct;
    const Grid* dose;
    size_t axis;
};

/// Fills `table[s - loS]` with the inclusive dose-index run that resamples to CT index `s`.
///
/// The decision is made by calling the SAME `Grid::voxelToPatient` / `Grid::patientToVoxel` pair
/// that `Grid::resampleMaskNearestToGrid` applies to each dose voxel, and rounding the same
/// component the same way. That is deliberate: the preimage must be decided on the *identical
/// double bits*, not on an algebraically equivalent closed form. An inverted expression
/// (`(origin + t·d)/D` versus `((origin + t·d) − origin)/D`) can differ by one ulp, and one ulp is
/// exactly what flips a nearest-neighbour tie — and ties are the interesting case here, because
/// when the two origins are offset by half a CT step, dose centres land exactly between CT planes
/// and the tie decides which residue class of CT indices is reachable (see the unreachable-slice
/// note in PlanAnalysis.hpp).
///
/// Built by ONE forward scan of the dose axis (doseN evaluations, cost independent of mask
/// size). Do not replace it with a seed-and-walk from each CT voxel's nearest dose index: when
/// the CT is coarser than the dose grid the preimage is a long run not centred on that seed.
///
/// Contiguity is *verified*, not assumed: a constant-spacing axis-aligned map makes each preimage a
/// single run, but if the data ever says otherwise (negative spacing, degenerate grid) the scan
/// reports failure and the caller falls back to the exact target-driven reference. The fast path's
/// equivalence is therefore a checked property, not an argument.
bool buildAxisPreimageTable(const AxisPreimage& map, size_t loS, size_t hiS, size_t doseN,
                            std::vector<AxisRange>& table) {
    table.assign(hiS - loS + 1, AxisRange{});
    std::vector<int32_t> hits(hiS - loS + 1, 0);
    for (int64_t t = 0; t < static_cast<int64_t>(doseN); ++t) {
        Vec3 probe = {0.0, 0.0, 0.0};
        probe[map.axis] = static_cast<double>(t);
        const Vec3 c = map.ct->patientToVoxel(map.dose->voxelToPatient(probe));
        const int64_t s = static_cast<int64_t>(std::round(c[map.axis]));
        if (s < static_cast<int64_t>(loS) || s > static_cast<int64_t>(hiS)) continue;
        AxisRange& r = table[static_cast<size_t>(s) - loS];
        if (r.empty()) r.lo = static_cast<int32_t>(t);
        r.hi = static_cast<int32_t>(t);
        ++hits[static_cast<size_t>(s) - loS];
    }
    for (size_t k = 0; k < table.size(); ++k) {
        if (table[k].empty()) continue;
        if (hits[k] != table[k].hi - table[k].lo + 1) return false;   // non-contiguous preimage
    }
    return true;
}

/// Bit over the dose grid, used to dedupe the resampled mask. 1 bit per dose voxel (1.7 MB for a
/// 13.7 M-voxel Burdenko dose grid) instead of the 66 MB the target-driven path transiently
/// allocates for a CT-sized `unsigned char` mask plus its reserve.
class DoseIndexBitmap {
public:
    explicit DoseIndexBitmap(size_t n) : m_words((n + 63) / 64, 0) {}
    /// Sets bit `i`; returns true if it was not set before (i.e. this index is new).
    bool insert(size_t i) {
        const size_t word = i >> 6;
        const uint64_t mask = uint64_t{1} << (i & 63);
        if (m_words[word] & mask) return false;
        m_words[word] |= mask;
        return true;
    }

private:
    std::vector<uint64_t> m_words;
};

} // namespace

std::vector<size_t> PlanAnalysis::resampleTargetMaskOntoDoseGrid(
    const Grid& ctGrid, const Grid& doseGrid, const std::vector<size_t>& ctVoxels)
{
    if (ctVoxels.empty()) return {};

    const auto ctDims = ctGrid.getDimensions();
    const auto doseDims = doseGrid.getDimensions();
    const Vec3 ctSp = ctGrid.getSpacing();
    const Vec3 doseSp = doseGrid.getSpacing();
    const size_t doseN = doseGrid.getNumVoxels();

    // The fast path needs the two grids to share the axis-aligned orientation, so that the map is
    // separable per axis and bit-identical to the transform the engine path uses. Imported DICOM
    // grids always do (ImageOrientationPatientDefaults to {1,0,0,0,1,0} on both CT and RTDOSE);
    // anything else takes the exact-but-O(dose-grid) scan.
    const Vec3 kI{1.0, 0.0, 0.0}, kJ{0.0, 1.0, 0.0};
    const bool axisAligned =
        ctGrid.getRowDirection() == kI && ctGrid.getColumnDirection() == kJ &&
        doseGrid.getRowDirection() == kI && doseGrid.getColumnDirection() == kJ &&
        ctSp[0] != 0.0 && ctSp[1] != 0.0 && ctSp[2] != 0.0 &&
        doseSp[0] != 0.0 && doseSp[1] != 0.0 && doseSp[2] != 0.0;
    if (!axisAligned) {
        logResampleFallback("grid orientation not axis-aligned");
        return Grid::resampleMaskNearestToGrid(ctGrid, doseGrid, ctVoxels);
    }

    // Cost guard, decided BEFORE any per-voxel work: the fast path costs ~O(mask + emission) and the
    // target-driven scan costs ~O(dose grid), so the fast path is the cheaper exact map whenever the
    // dose indices it is expected to emit are fewer than the dose grid has voxels. `emission` is
    // estimated as mask * prod_a max(1, |ctSp[a]/doseSp[a]|): a masked CT voxel claims roughly one
    // dose voxel per unit of volume ratio, and `max(1, .)` floors that at 1 per axis so a CT finer
    // than (or matched to) the dose grid contributes its own size rather than an inflated multiple.
    //
    // SCOPE OF THE GUARANTEE — the fast path is never slower than the reference ONLY for masks below
    // roughly 60 % of the dose grid. At emission factor 1 the fast path's cost is O(mask) PLUS a
    // dose-grid-sized bitmap, so once mask/doseN passes ~0.6 the bitmap dominates and the fast path
    // loses. The measured ratios and the concrete timings behind that bound are in docs/core.md,
    // "Volume conventions". NOT REACHABLE ON THIS COHORT — the largest mask/doseN observed among
    // non-declined target rows sits well inside the bound (the figure is in the same doc section),
    // so no plan on disk regresses; the guard is left as it is because tightening it would decline
    // real plans to protect a case that does not occur.
    //
    // A wrong guess here costs time, never correctness: both branches are exact and agree voxel for
    // voxel (see the fast-path equivalence tests), so this is purely a performance decision.
    double emissionFactor = 1.0;
    for (size_t a = 0; a < 3; ++a)
        emissionFactor *= std::max(1.0, std::abs(ctSp[a] / doseSp[a]));
    if (emissionFactor * static_cast<double>(ctVoxels.size()) > static_cast<double>(doseN)) {
        logResampleFallback("cost guard",
                            "estimated emission " +
                                std::to_string(static_cast<long long>(
                                    emissionFactor * ctVoxels.size())) +
                                " exceeds dose grid " + std::to_string(doseN) + " voxels");
        return Grid::resampleMaskNearestToGrid(ctGrid, doseGrid, ctVoxels);
    }

    // Per-axis tables: which dose indices each CT index claims. Built over the CT index range the
    // mask actually touches, so the table costs (mask extent) rather than (grid size).
    std::array<size_t, 3> loS = {ctDims[0], ctDims[1], ctDims[2]};
    std::array<size_t, 3> hiS = {0, 0, 0};
    const size_t ctNx = ctDims[0], ctNy = ctDims[1];
    for (const size_t idx : ctVoxels) {
        if (idx >= ctGrid.getNumVoxels()) continue;   // same guard the engine path applies
        const size_t iz = idx / (ctNx * ctNy);
        const size_t rem = idx % (ctNx * ctNy);
        const size_t iy = rem / ctNx;
        const size_t ix = rem % ctNx;
        loS[0] = std::min(loS[0], ix); hiS[0] = std::max(hiS[0], ix);
        loS[1] = std::min(loS[1], iy); hiS[1] = std::max(hiS[1], iy);
        loS[2] = std::min(loS[2], iz); hiS[2] = std::max(hiS[2], iz);
    }
    if (loS[0] > hiS[0]) return {};   // every index was out of range

    std::array<AxisPreimage, 3> maps = {
        AxisPreimage{&ctGrid, &doseGrid, 0}, AxisPreimage{&ctGrid, &doseGrid, 1},
        AxisPreimage{&ctGrid, &doseGrid, 2}};
    std::array<std::vector<AxisRange>, 3> table;
    for (size_t a = 0; a < 3; ++a) {
        if (!buildAxisPreimageTable(maps[a], loS[a], hiS[a], doseDims[a], table[a])) {
            logResampleFallback("per-axis preimage not contiguous");
            return Grid::resampleMaskNearestToGrid(ctGrid, doseGrid, ctVoxels);
        }
    }
    // An empty run in `table` is not an error: it is the unreachable-slice case, and it is what
    // makes V_TV empty for a target thinner than the dose voxels along one axis.

    // Emit the Cartesian product of the three per-axis preimages for every masked CT voxel. A dose
    // voxel is claimed by the mask exactly when its nearest CT voxel is masked, and for this
    // orientation that condition factorises per axis — which is what makes this the SAME set the
    // target-driven scan builds, not merely a similar one. (A plain "scatter each CT voxel onto the
    // dose voxel nearest to it" map is NOT: it keeps one dose voxel per CT voxel, so it under-counts
    // V_TV when the CT is coarser and over-counts it — overlap sampling — when the dose grid is.)
    //
    // Dedupe uses `DoseIndexBitmap` (see its doc) rather than sort+unique, which would
    // cost an O(V log V) sort of up to one index per dose voxel per target. Emission
    // order is mask order; the only consumers count voxels, so ordering cannot move a
    // result, and it is deterministic for a given mask.
    std::vector<size_t> mapped;
    mapped.reserve(ctVoxels.size());
    DoseIndexBitmap seen(doseN);
    const size_t doseNx = doseDims[0], doseNy = doseDims[1];
    for (const size_t idx : ctVoxels) {
        if (idx >= ctGrid.getNumVoxels()) continue;
        const size_t iz = idx / (ctNx * ctNy);
        const size_t rem = idx % (ctNx * ctNy);
        const size_t iy = rem / ctNx;
        const size_t ix = rem % ctNx;
        const AxisRange& rx = table[0][ix - loS[0]];
        const AxisRange& ry = table[1][iy - loS[1]];
        const AxisRange& rz = table[2][iz - loS[2]];
        if (rx.empty() || ry.empty() || rz.empty()) continue;
        for (int32_t tz = rz.lo; tz <= rz.hi; ++tz) {
            const size_t zBase = static_cast<size_t>(tz) * doseNx * doseNy;
            for (int32_t ty = ry.lo; ty <= ry.hi; ++ty) {
                const size_t yBase = zBase + static_cast<size_t>(ty) * doseNx;
                for (int32_t tx = rx.lo; tx <= rx.hi; ++tx) {
                    const size_t doseIdx = yBase + static_cast<size_t>(tx);
                    if (seen.insert(doseIdx)) mapped.push_back(doseIdx);
                }
            }
        }
    }
    return mapped;
}

std::vector<StructureDoseStats> PlanAnalysis::computeStats(
    const DoseMatrix& dose,
    const PatientData& patient,
    const Grid& doseGrid,
    double prescribedDose,
    const std::vector<Grid>& comparisonGrids)
{
    std::vector<StructureDoseStats> results;

    const auto* ss = patient.getStructureSet();
    if (!ss) return results;

    const auto& ctGrid = patient.getGrid();
    const double* doseData = dose.data();
    size_t doseSize = dose.size();

    // Dose grid dimensions for bounds checking
    auto doseDims = doseGrid.getDimensions();
    double dNx = static_cast<double>(doseDims[0]);
    double dNy = static_cast<double>(doseDims[1]);
    double dNz = static_cast<double>(doseDims[2]);

    // CT grid dimensions for index decomposition
    auto ctDims = ctGrid.getDimensions();
    size_t ctNx = ctDims[0], ctNy = ctDims[1];

    // Grid caches its transforms lazily; initialise them before parallel sampling.
    //
    // LOAD-BEARING, not a warm-up nicety: Grid::updateMatricesIfNeeded mutates `mutable` cache
    // fields (m_sliceDir, m_directionMatrix, m_inverseDirectionMatrix, m_matricesDirty) behind a
    // NON-atomic dirty flag, so the first call on a grid is a data race if two threads can make
    // it. This line — and only this line — makes every later concurrent call inside the OpenMP
    // region below safe: after it the flag is false and those calls return immediately without
    // touching a single field. The per-target resample (resampleTargetMaskOntoDoseGrid) and the
    // dose sampling loop both call voxelToPatient/patientToVoxel from several threads at once.
    // Do not remove, reorder, or make any of these calls conditional on a branch that a given
    // structure set might not reach.
    ctGrid.getSliceDirection();
    doseGrid.getSliceDirection();
    for (const auto& grid : comparisonGrids) grid.getSliceDirection();

    // Volume of one CT voxel: structure voxel indices live on the CT grid, so their physical
    // volume comes from the CT spacing (per-axis — anisotropic CTs are the norm, not the
    // exception). Used for volumeCm3 and integral dose.
    const double ctVoxelVolumeCm3 = voxelVolumeCm3(ctGrid);

    // Dose-grid voxel volume, used for the isodose volumes entering Paddick CI / R50 / GI / DSC.
    const double doseVoxelVolumeCm3 = voxelVolumeCm3(doseGrid);

    // Voxel counts on the DOSE grid at each isodose level (1.0, 0.9 … 0.2 × Rx). One pass over
    // the dose grid serves every target; index 0 is the reference isodose, index 5 the 50 % one.
    const std::array<size_t, kNumIsoLevels> isoCounts =
        countIsoLevels(doseData, doseSize, prescribedDose);

    // The dose BUFFER must cover the dose GRID. `DoseMatrix::allocate` sizes the buffer from the
    // grid, so they agree in every production path; when they do not (a grid set after allocation,
    // a hand-built matrix), the resampled target mask can name indices the buffer does not hold.
    // Decided ONCE here, outside the parallel region, so the per-target handling below is a branch
    // on a constant rather than a silent `continue` that would shrink the CI numerator while
    // leaving the denominator whole (which breaks R50 ≥ 1 for a fully covered target).
    const bool doseBufferTruncated = doseSize < doseGrid.getNumVoxels();
    if (doseBufferTruncated) {
        Logger::warn("Plan analysis: dose buffer holds " + std::to_string(doseSize) +
                     " voxels but the dose grid declares " +
                     std::to_string(doseGrid.getNumVoxels()) +
                     "; target volumes on the dose lattice are truncated to the buffer");
    }

    // Collect non-empty structure indices for OpenMP parallelization
    std::vector<size_t> structIndices;
    for (size_t si = 0; si < ss->getCount(); ++si) {
        const auto* structure = ss->getStructure(si);
        if (structure && !structure->getVoxelIndices().empty())
            structIndices.push_back(si);
    }

    results.resize(structIndices.size());

    #pragma omp parallel for schedule(dynamic)
    for (size_t idx = 0; idx < structIndices.size(); ++idx) {
        size_t si = structIndices[idx];
        const auto* structure = ss->getStructure(si);

        const auto& ctVoxels = structure->getVoxelIndices();

        // Collect dose values via trilinear interpolation at each CT-voxel center.
        // This preserves the fine CT-resolution structure boundary instead of
        // rounding to nearest dose voxel (which dilates the boundary).
        std::vector<double> doseValues;
        doseValues.reserve(ctVoxels.size());
        for (size_t idx : ctVoxels) {
            // Decompose flat CT index to (ix, iy, iz)
            size_t iz = idx / (ctNx * ctNy);
            size_t rem = idx % (ctNx * ctNy);
            size_t iy = rem / ctNx;
            size_t ix = rem % ctNx;

            // CT voxel center → patient LPS → fractional dose voxel
            Vec3 lps = ctGrid.voxelToPatient({
                static_cast<double>(ix),
                static_cast<double>(iy),
                static_cast<double>(iz)});
            Vec3 fijk = doseGrid.patientToVoxel(lps);

            // Skip if outside dose grid (with small margin)
            if (fijk[0] < -0.5 || fijk[0] > dNx - 0.5 ||
                fijk[1] < -0.5 || fijk[1] > dNy - 0.5 ||
                fijk[2] < -0.5 || fijk[2] > dNz - 0.5) {
                continue;
            }

            const bool coveredByAll = std::all_of(
                comparisonGrids.begin(), comparisonGrids.end(), [&](const Grid& grid) {
                    const auto voxel = grid.patientToVoxel(lps);
                    const auto dims = grid.getDimensions();
                    for (size_t axis = 0; axis < 3; ++axis) {
                        if (dims[axis] == 0 || voxel[axis] < -0.5 ||
                            voxel[axis] > static_cast<double>(dims[axis]) - 0.5)
                            return false;
                    }
                    return true;
                });
            if (!coveredByAll) continue;

            doseValues.push_back(dose.interpolateAt(fijk[0], fijk[1], fijk[2]));
        }
        if (doseValues.empty()) continue;

        // Sort for percentile calculations
        std::sort(doseValues.begin(), doseValues.end());

        StructureDoseStats stats;
        stats.name = structure->getName();
        stats.type = structure->getType();
        stats.numVoxels = doseValues.size();
        stats.totalStructureVoxels = ctVoxels.size();
        stats.sortedDoses = doseValues;

        // Basic stats
        // The GPU dose path stores fluence images and the FFT kernel in float32, so a physically
        // zeroed region can come back as a tiny negative (e.g. -7e-16 Gy) after interpolation.
        // Dose cannot be negative: report min as 0 there (std::max also normalises -0.0 to +0.0).
        stats.minDose = std::max(0.0, doseValues.front());
        stats.maxDose = doseValues.back();
        stats.meanDose = std::accumulate(doseValues.begin(), doseValues.end(), 0.0) / doseValues.size();

        // Standard deviation
        double sqSum = 0.0;
        for (double d : doseValues) {
            double diff = d - stats.meanDose;
            sqSum += diff * diff;
        }
        stats.stdDose = std::sqrt(sqSum / doseValues.size());

        // Dx% values
        stats.d2 = computeDx(doseValues, 2.0);
        stats.d5 = computeDx(doseValues, 5.0);
        stats.d50 = computeDx(doseValues, 50.0);
        stats.d95 = computeDx(doseValues, 95.0);
        stats.d98 = computeDx(doseValues, 98.0);

        // VxGy values
        stats.v20 = computeVx(doseValues, 20.0);
        stats.v40 = computeVx(doseValues, 40.0);
        stats.v50 = computeVx(doseValues, 50.0);
        stats.v60 = computeVx(doseValues, 60.0);

        // Quality indices for targets
        bool isTarget = (stats.type.find("TARGET") != std::string::npos ||
                        stats.name.find("PTV") != std::string::npos ||
                        stats.name.find("CTV") != std::string::npos ||
                        stats.name.find("GTV") != std::string::npos);

        size_t voxelsAboveRxInTarget = 0;
        if (isTarget) {
            // CI = V_Rx_in_target / V_target (ideally 1.0). This is a coverage ratio, not
            // Paddick's CI; paddickCI below is the conformity index proper.
            for (double d : doseValues) {
                if (d >= prescribedDose) ++voxelsAboveRxInTarget;
            }
            stats.conformityIndex = static_cast<double>(voxelsAboveRxInTarget) / doseValues.size();

            // HI = (D2 - D98) / D50 (ideally 0.0 — homogeneous)
            if (stats.d50 > 0.0) {
                stats.homogeneityIndex = (stats.d2 - stats.d98) / stats.d50;
            }
        }

        // ── Geometric plan-quality descriptors (reporting only; see StructureDoseStats) ──
        stats.volumeCm3 = static_cast<double>(doseValues.size()) * ctVoxelVolumeCm3;

        // Integral dose: a plain sequential sum over the sorted samples, so it is
        // deterministic and identical on every thread schedule. Sorted ascending, so the
        // accumulation order is fixed by the sort, not by the sampling order.
        double doseSum = 0.0;
        for (double d : doseValues) doseSum += d;
        stats.integralDoseGyCm3 = doseSum * ctVoxelVolumeCm3;

        if (structure->isExternal()) {
            stats.bodySource = bodySourceOf(*structure);
        }

        if (isTarget && prescribedDose > 0.0) {
            // ── One lattice for every volume in the CI family ────────────────────────────────
            // Paddick's CI = V_TV,RI² / (V_TV · V_RI) is bounded by 1 *only* because
            // V_TV,RI ≤ min(V_TV, V_RI) — and that inclusion holds only when all three volumes
            // are counted on the SAME voxel lattice. Measuring the target volumes on the CT
            // lattice and the isodose volumes on the dose lattice breaks the bound: a target
            // fully inside the reference isodose then reports CI > 1 and R50 < 1 (a 50 % isodose
            // volume smaller than the target it contains). So the target mask is resampled onto
            // the dose lattice here, and V_TV, V_TV,RI and V_PI,i are counted there.
            //
            // The resampling is the engine's own nearest-neighbour CT→dose map, applied by
            // `resampleTargetMaskOntoDoseGrid` (see its doc for why a second implementation).
            // Both sides use FIRST-COMPONENT-FASTEST flat indices (idx = i + j·nx + k·nx·ny),
            // which is NOT the row-major order the CT volume data is stored in (docs/dose.md).
            // V_TV is the target's dose-grid footprint and V_RI is a whole-grid quantity;
            // `comparisonGrids` deliberately does NOT trim this mask — see docs/core.md,
            // "Volume conventions".
            std::vector<size_t> tvOnDoseGrid =
                resampleTargetMaskOntoDoseGrid(ctGrid, doseGrid, ctVoxels);

            // The resample bounds-checks against the DOSE GRID's dimensions, so an index can still
            // lie outside the dose BUFFER if the two disagree (a DoseMatrix that was never
            // allocated to its own grid). Drop those from V_TV as well as from the isodose counts
            // below: dropping them only from the counts would shrink the numerator and leave the
            // denominator whole, which breaks R50 ≥ 1 for a fully covered target. The condition is
            // warned about once before the parallel region (`doseBufferTruncated`).
            if (doseBufferTruncated) {
                tvOnDoseGrid.erase(
                    std::remove_if(tvOnDoseGrid.begin(), tvOnDoseGrid.end(),
                                   [&](size_t i) { return i >= doseSize; }),
                    tvOnDoseGrid.end());
            }

            // An EMPTY dose-lattice footprint is not a zero-conformity plan: nearest-
            // neighbour resampling can miss a target thinner than the dose voxels along an
            // axis entirely (see StructureDoseStats::paddickCI and docs/core.md, "Volume
            // conventions"). Flag it; never fall back to the CT lattice or overlap-sample.
            if (tvOnDoseGrid.empty()) {
                stats.indicesUnavailableReason =
                    "target thinner than the dose voxels along one axis - conformity indices "
                    "not measurable on this grid";
                Logger::warn("Plan analysis: target " + stats.name +
                             " resamples to an empty dose-lattice mask (" +
                             std::to_string(ctVoxels.size()) +
                             " CT voxels, all covered by the dose grid). Paddick CI, R50 and GI "
                             "are not measurable: the dose grid is coarser than the target along "
                             "at least one axis and nearest-neighbour resampling cannot reach it.");
            }

            // Target voxel counts at each isodose level, read from the NATIVE dose values on the
            // dose lattice (no interpolation: we are on the dose grid itself). Integer counts, so
            // the result does not depend on any summation order.
            std::array<size_t, kNumIsoLevels> targetAbove{};
            for (const size_t doseIdx : tvOnDoseGrid) {
                const double d = doseData[doseIdx];
                for (size_t k = 0; k < kNumIsoLevels; ++k) {
                    // Same `isoThreshold` the whole-grid counts use, so a voxel on the boundary is
                    // counted in V_RI and V_PI by the identical comparison (see `isoThreshold`).
                    if (d >= isoThreshold(kIsoLevelTenths[k], prescribedDose)) ++targetAbove[k];
                }
            }

            // Every volume below is a dose-lattice volume in cm³.
            const double vTarget = static_cast<double>(tvOnDoseGrid.size()) * doseVoxelVolumeCm3;
            const double vRefIso = static_cast<double>(isoCounts[0]) * doseVoxelVolumeCm3;
            const double vTvRef = static_cast<double>(targetAbove[0]) * doseVoxelVolumeCm3;

            // Paddick's normalised conformity index: CI = (V_TV,RI)² / (V_TV · V_RI).
            // targetAbove[0] ≤ tvOnDoseGrid.size() and ≤ isoCounts[0] by construction, so CI ≤ 1.
            if (vTarget > 0.0 && vRefIso > 0.0) {
                stats.paddickCI = vTvRef * vTvRef / (vTarget * vRefIso);
            }

            // R50 = V_50% / V_target. When the target is fully inside the reference isodose, the
            // 50 % isodose contains it, so R50 ≥ 1 — which again only holds on one lattice.
            if (vTarget > 0.0) {
                stats.r50 = static_cast<double>(isoCounts[5]) * doseVoxelVolumeCm3 / vTarget;
            }

            // Gradient index: Σ_i V_RI,i / V_PI,i over the isodoses at 1.0, 0.9 … 0.2 × Rx.
            // V_PI,i (the target volume prescribed by level i) is targetAbove[i] · dose voxel
            // volume; V_RI,i is isoCounts[i] dose-grid voxels. Both on the dose lattice, so each
            // term is ≥ 1 wherever it is defined. A level whose prescribed volume is empty
            // contributes nothing (see the field comment).
            double gi = 0.0;
            for (size_t k = 0; k < kNumIsoLevels; ++k) {
                const double vPi = static_cast<double>(targetAbove[k]) * doseVoxelVolumeCm3;
                const double vRi = static_cast<double>(isoCounts[k]) * doseVoxelVolumeCm3;
                if (vPi > 0.0 && vRi > 0.0) gi += vRi / vPi;
            }
            stats.gradientIndex = gi;

            // DSC = (V_100% / V_50%)^(1/3). Both volumes are dose-grid volumes, so the voxel
            // volume cancels; 0 when the 50 % isodose is empty.
            if (isoCounts[5] > 0) {
                stats.doseGradientScore = std::cbrt(static_cast<double>(isoCounts[0]) /
                                                    static_cast<double>(isoCounts[5]));
            }
            stats.refIsoDoseVolumeCm3 = vRefIso;
            stats.halfRefIsoDoseVolumeCm3 =
                static_cast<double>(isoCounts[5]) * doseVoxelVolumeCm3;
            // The denominator R50 was actually formed with. It does NOT make Paddick CI
            // reproducible from the exported volumes: CI's numerator V_TV,RI (= targetAbove[0]) is
            // not exported. See the field comment in the header.
            stats.targetVolumeDoseGridCm3 = vTarget;
        }

        results[idx] = std::move(stats);
    }

    for (size_t idx = 0; idx < results.size(); ++idx) {
        if (results[idx].numVoxels == 0) {
            Logger::warn("Plan analysis: no common dose-grid coverage for structure " +
                         ss->getStructure(structIndices[idx])->getName() +
                         "; statistics omitted (outside-grid dose is unknown)");
        }
    }
    results.erase(std::remove_if(results.begin(), results.end(),
        [](const StructureDoseStats& stats) { return stats.numVoxels == 0; }), results.end());

    return results;
}

PlanQualityIndices PlanAnalysis::computePlanQualityIndices(
    const std::vector<StructureDoseStats>& stats,
    double prescribedDose,
    bool prescriptionIsFallback)
{
    PlanQualityIndices out;
    out.prescribedDoseGy = prescribedDose;
    out.prescriptionIsFallback = prescriptionIsFallback;

    // Target selection: largest sampled volume, but only among targets the prescription actually
    // covers. Without the coverage gate a large low-dose ROI named like a target ("Brain-PTV" on a
    // focal brain plan) wins on size and the aggregate reports indices of the wrong structure.
    // If nothing passes the gate, the largest is still used and targetWellCovered says so.
    //
    // Eligibility is `targetVolumeDoseGridCm3 > 0`, NOT "any index is non-zero": an OAR can
    // never have that field, so it cannot win the target slot however large it is; and a
    // measured target whose indices are legitimately all zero (a zero-dose plan) is still
    // selected and reported with targetWellCovered == false. A zero-dose plan must be loud,
    // not absent. See docs/core.md, "How the aggregate picks its target and body".
    const StructureDoseStats* target = nullptr;
    const StructureDoseStats* bestCovered = nullptr;
    const StructureDoseStats* unmeasurableTarget = nullptr;
    const StructureDoseStats* body = nullptr;
    std::string bodySourceSeen;
    bool bodyProvenanceConflict = false;
    for (const auto& s : stats) {
        if (!s.indicesUnavailableReason.empty() &&
            (!unmeasurableTarget || s.volumeCm3 > unmeasurableTarget->volumeCm3))
            unmeasurableTarget = &s;
        if (s.targetVolumeDoseGridCm3 > 0.0) {
            if (!target || s.volumeCm3 > target->volumeCm3) target = &s;
            if (s.conformityIndex >= PlanQualityIndices::kMinTargetCoverage &&
                (!bestCovered || s.volumeCm3 > bestCovered->volumeCm3))
                bestCovered = &s;
        }
        if (s.bodySource.empty()) continue;
        if (!body || s.volumeCm3 > body->volumeCm3) body = &s;
        if (bodySourceSeen.empty()) bodySourceSeen = s.bodySource;
        else if (bodySourceSeen != s.bodySource) bodyProvenanceConflict = true;
    }
    if (bestCovered) target = bestCovered;

    if (!target || !body || bodyProvenanceConflict) {
        // Name the real reason — see PlanQualityIndices::note for why the generic wording
        // is wrong in the case that matters most.
        if (bodyProvenanceConflict)
            out.note = "unavailable: the structure set contains both an imported EXTERNAL and a "
                       "generated BODY, so the integral dose has no single provenance";
        else if (!body)
            out.note = "unavailable: no external/body structure in this plan";
        else if (unmeasurableTarget)
            out.note = "unavailable: " + unmeasurableTarget->name + " - " +
                       unmeasurableTarget->indicesUnavailableReason;
        else
            out.note = std::string("unavailable: ") + PlanQualityIndices::kGenericUnavailableNote;
        return out;
    }

    out.valid = true;
    out.hasBody = true;
    out.targetWellCovered = target->conformityIndex >= PlanQualityIndices::kMinTargetCoverage;
    out.bodyName = body->name;
    out.bodySource = body->bodySource;
    out.bodyVolumeCm3 = body->volumeCm3;
    out.integralDoseGyCm3 = body->integralDoseGyCm3;
    out.meanBodyDoseGy = body->volumeCm3 > 0.0
        ? body->integralDoseGyCm3 / body->volumeCm3 : 0.0;

    out.targetName = target->name;
    out.targetVolumeCm3 = target->volumeCm3;
    out.targetVolumeDoseGridCm3 = target->targetVolumeDoseGridCm3;
    out.referenceIsoDoseVolumeCm3 = target->refIsoDoseVolumeCm3;
    out.halfRefIsoDoseVolumeCm3 = target->halfRefIsoDoseVolumeCm3;
    out.conformityIndex = target->conformityIndex;
    out.homogeneityIndex = target->homogeneityIndex;
    out.paddickCI = target->paddickCI;
    out.r50 = target->r50;
    out.gradientIndex = target->gradientIndex;
    out.doseGradientScore = target->doseGradientScore;
    return out;
}

std::vector<DVHCurveData> PlanAnalysis::computeDVHCurves(
    const std::vector<StructureDoseStats>& stats,
    double maxDose,
    int numBins)
{
    std::vector<DVHCurveData> curves;

    for (const auto& s : stats) {
        DVHCurveData curve;
        curve.structureName = s.name;
        curve.doses.resize(numBins);
        curve.volumes.resize(numBins);

        double step = maxDose / (numBins - 1);
        const auto& sorted = s.sortedDoses;

        for (int i = 0; i < numBins; ++i) {
            double doseThreshold = i * step;
            curve.doses[i] = static_cast<float>(doseThreshold);

            // Cumulative DVH: % volume receiving >= threshold
            auto it = std::lower_bound(sorted.begin(), sorted.end(), doseThreshold);
            size_t countAbove = sorted.end() - it;
            curve.volumes[i] = static_cast<float>(100.0 * countAbove / sorted.size());
        }

        curves.push_back(std::move(curve));
    }

    return curves;
}

void PlanAnalysis::print(const std::vector<StructureDoseStats>& stats, std::ostream& os) {
    os << "\n╔══════════════════════════════════════════════════════════════════════════════╗\n";
    os << "║                           PLAN ANALYSIS                                      ║\n";
    os << "╚══════════════════════════════════════════════════════════════════════════════╝\n\n";

    for (const auto& s : stats) {
        bool isTarget = (s.type.find("TARGET") != std::string::npos ||
                        s.name.find("PTV") != std::string::npos ||
                        s.name.find("CTV") != std::string::npos ||
                        s.name.find("GTV") != std::string::npos);

        os << "┌─ " << s.name << " (" << s.type << ") ── " << s.numVoxels << " voxels ─┐\n";
        os << "│  Dose:  min = " << std::fixed << std::setprecision(2)
           << std::setw(7) << s.minDose << " Gy  |  max = "
           << std::setw(7) << s.maxDose << " Gy  |  mean = "
           << std::setw(7) << s.meanDose << " Gy  |  std = "
           << std::setw(7) << s.stdDose << " Gy\n";

        os << "│  Dx%:   D2  = " << std::setw(7) << s.d2
           << " Gy  |  D5  = " << std::setw(7) << s.d5
           << " Gy  |  D50 = " << std::setw(7) << s.d50
           << " Gy  |  D95 = " << std::setw(7) << s.d95
           << " Gy  |  D98 = " << std::setw(7) << s.d98 << " Gy\n";

        os << "│  VxGy:  V20 = " << std::setw(6) << std::setprecision(1) << s.v20
           << "%  |  V40 = " << std::setw(6) << s.v40
           << "%  |  V50 = " << std::setw(6) << s.v50
           << "%  |  V60 = " << std::setw(6) << s.v60 << "%\n";

        if (isTarget) {
            os << "│  CI = " << std::setprecision(3) << s.conformityIndex
               << "  |  HI = " << std::setprecision(3) << s.homogeneityIndex << "\n";
            // An unmeasurable conformity family is stated as such rather than printed as a row of
            // zeros: 0 reads as "no conformity", which is a different claim.
            if (!s.indicesUnavailableReason.empty()) {
                os << "│  PaddickCI / R50 / GI / DSC: NOT MEASURABLE — "
                   << s.indicesUnavailableReason << "\n";
            } else {
                os << "│  PaddickCI = " << std::setprecision(3) << s.paddickCI
                   << "  |  R50 = " << std::setprecision(3) << s.r50
                   << "  |  GI = " << std::setprecision(3) << s.gradientIndex
                   << "  |  DSC = " << std::setprecision(3) << s.doseGradientScore << "\n";
            }
        }
        os << "│  Vol = " << std::setprecision(2) << s.volumeCm3 << " cm3";
        if (s.integralDoseGyCm3 > 0.0) {
            os << "  |  Integral dose = " << std::setprecision(1) << s.integralDoseGyCm3
               << " Gy*cm3";
            if (!s.bodySource.empty()) os << "  [" << s.bodySource << "]";
        }
        os << "\n";
        os << "└──────────────────────────────────────────────────────────────────────────────┘\n\n";
    }
}

void PlanAnalysis::printPlanQualityIndices(const PlanQualityIndices& q, std::ostream& os) {
    os << "\n=== Plan Quality Indices (geometric descriptors on estimated dose — not clinical) ===\n";
    if (!q.valid) {
        // The specific reason when there is one (see PlanQualityIndices::note); the generic
        // wording only when nothing more specific could be determined.
        os << "  " << (q.note.empty()
                          ? std::string("unavailable: ") + PlanQualityIndices::kGenericUnavailableNote
                          : q.note) << "\n";
        return;
    }
    os << "  Prescription:        " << std::fixed << std::setprecision(2)
       << q.prescribedDoseGy << " Gy";
    // A fabricated divisor must not read as a plan fact: the prescription is the divisor of every
    // index below, and "60.00 Gy" printed bare is indistinguishable from a plan that says 60 Gy.
    if (q.prescriptionIsFallback)
        os << "  (assumed — plan carries no prescription)";
    os << "\n";
    os << "  Target:              " << q.targetName
       << "  (V = " << std::setprecision(2) << q.targetVolumeCm3 << " cm3)\n";
    // The fallback case is exactly when the reader needs to know: the indices below then describe
    // a target the prescription does not cover. Surfaced rather than left in the struct.
    // The gate is cast to an int rather than printed with setprecision(0), which would otherwise
    // leak into every line below it and strip their decimals.
    os << "  Target well covered: " << (q.targetWellCovered ? "yes" : "NO")
       << "  (gate: >= " << static_cast<int>(100.0 * PlanQualityIndices::kMinTargetCoverage)
       << "% of its volume at the prescription"
       << (q.targetWellCovered ? "" : "; largest target used as fallback") << ")\n";
    os << "  Body:                " << q.bodyName << "  [" << q.bodySource << "]"
       << "  (V = " << q.bodyVolumeCm3 << " cm3)\n";
    os << "  Integral dose:       " << std::setprecision(1) << q.integralDoseGyCm3
       << " Gy*cm3   (mean body dose " << std::setprecision(2) << q.meanBodyDoseGy << " Gy)\n";
    os << "  V_RI / V_50%:        " << std::setprecision(2) << q.referenceIsoDoseVolumeCm3
       << " / " << q.halfRefIsoDoseVolumeCm3 << " cm3\n";
    // The R50 denominator, printed so R50 (= V_50% / V_TV) can be reproduced from the printed
    // volumes. Paddick CI cannot be: its numerator V_TV,RI is not exported anywhere.
    os << "  V_TV (dose grid):    " << q.targetVolumeDoseGridCm3
       << " cm3   (V_TV (CT sampled): " << q.targetVolumeCm3 << " cm3)\n";
    os << "  CI(coverage) = " << std::setprecision(3) << q.conformityIndex
       << "  HI = " << q.homogeneityIndex
       << "  PaddickCI = " << q.paddickCI
       << "  R50 = " << q.r50
       << "  GI = " << q.gradientIndex
       << "  DSC = " << q.doseGradientScore << "\n";
}

} // namespace optirad
