#include "validation/SlabPhantom.hpp"

#include "core/PatientData.hpp"
#include "core/Beam.hpp"
#include "core/workflow/DoseCalculationPipeline.hpp"
#include "core/workflow/PlanBuilder.hpp"
#include "dose/FluenceDoseOperator.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace optirad {

double SlabPhantom::redOfHu(int hu) {
    // Must stay a pass-through to the engine's curve. A duplicated knot table here would let the
    // harness predict from the same numbers it is checked against, so a uniformly wrong curve would
    // still produce a passing harness.
    return PatientData::relativeElectronDensity(hu);
}

namespace {

/// Snap a depth [mm] below the surface up to the voxel grid. This is the fill's own rule: a voxel
/// belongs to the layer whose half-open depth range contains the voxel's START, so a boundary a few
/// ULPs above a grid multiple still admits the voxel that starts on it. Any tolerance here would
/// snap that boundary DOWN to the multiple and predict a phantom the fill does not build.
///
/// CANONICAL statement of the grid invariant; elsewhere by cross-reference only. `ceil(b / res)`
/// selects the same voxel the fill selects exactly when the QUOTIENT `b / res` is exact in double
/// arithmetic - which is NOT the same condition as "b is a multiple of res". The dividing line is the
/// binary representability of `res`, not the magnitude or alignment of b: when `res` is a finite
/// binary fraction the quotient of a grid multiple is exact and the two agree at every boundary;
/// otherwise the quotient can land a ULP off an integer and this snaps one voxel away from the fill.
/// `kSlabDefaultResolutionMm` is such a fraction and is the only resolution this codebase uses, but
/// `SlabPhantomConfig::resolutionMm` is public, so the divergent regime is reachable by
/// configuration. Worked examples are pinned by
/// `SlabPhantomTest.NonRepresentableResolutionDivergesByOneVoxelPerBoundary`; docs/dose.md, "WaterPhantom
/// and SlabPhantom", states the consequence for the expected WEL.
inline double snapUp(double depthMm, double res) { return std::ceil(depthMm / res) * res; }

} // namespace

double SlabPhantom::quantisedLayerThickness(const std::vector<SlabLayer>& layers, size_t index,
                                            double resolutionMm) {
    const double nominal = layers[index].thicknessMm;
    if (!(resolutionMm > 0.0)) return nominal;

    // Boundaries of the layer as the CT fill sees them: the voxel grid, snapped outward, because a
    // voxel takes the material of the layer containing its depth START (see SlabPhantom::compute).
    double lo = 0.0;
    for (size_t l = 0; l < index; ++l) lo += layers[l].thicknessMm;
    const double hi = lo + nominal;
    const double qLo = snapUp(lo, resolutionMm);
    const double qHi = snapUp(hi, resolutionMm);
    // No "already on the grid" shortcut: deciding alignment with a tolerance misfires on a boundary
    // a few ULPs above a multiple (see the invariant at snapUp). Snapping both boundaries up
    // independently does NOT merely widen a layer - a layer can widen, shrink, or vanish; what is
    // conserved is the total path length across the stack, because every boundary snaps to the same
    // grid line. A zero thickness is not only a sub-voxel layer ending on a grid line: it also covers
    // any layer whose two boundaries land on the same one, and the CT fill agrees - it gives that
    // layer's material to no voxel at all.
    return std::max(0.0, qHi - qLo);
}

double SlabPhantom::waterEquivalentDepth(const std::vector<SlabLayer>& layers, double depthMm,
                                         double xMm, double resolutionMm) {
    double wel = 0.0;
    double remaining = depthMm;
    for (size_t l = 0; l < layers.size(); ++l) {
        if (remaining <= 0.0) break;
        const SlabLayer& layer = layers[l];
        const double t = std::min(quantisedLayerThickness(layers, l, resolutionMm), remaining);
        // A layer that does not cover this lateral line is water along it.
        const double red = (xMm >= layer.xMinMm && xMm < layer.xMaxMm) ? redOfHu(layer.hu) : 1.0;
        wel += t * red;
        remaining -= t;
    }
    // Depth beyond the configured stack travels through water.
    if (remaining > 0.0) wel += remaining;
    return wel;
}

SlabPhantomResult SlabPhantom::compute(const SlabPhantomConfig& cfg) {
    const double res = cfg.resolutionMm;
    const size_t nx = size_t(std::round(2.0 * cfg.lateralHalfSizeMm / res));
    const size_t ny = size_t(std::round(cfg.depthMm / res));
    const size_t nz = nx;
    const Vec3 origin = {-cfg.lateralHalfSizeMm, -cfg.isocenterDepthMm, -cfg.lateralHalfSizeMm};

    // Grid index order is [y, x, z], as in WaterPhantom / matRad.
    Grid grid;
    grid.setDimensions(ny, nx, nz);
    grid.setSpacing(res, res, res);
    grid.setOrigin(origin);

    // Layer boundaries in mm below the surface.
    std::vector<double> bounds;
    bounds.reserve(cfg.layers.size() + 1);
    bounds.push_back(0.0);
    for (const auto& layer : cfg.layers) {
        if (!(layer.thicknessMm > 0.0)) throw std::runtime_error("SlabPhantom: non-positive layer thickness");
        bounds.push_back(bounds.back() + layer.thicknessMm);
    }

    auto ct = std::make_unique<Volume<int16_t>>();
    ct->setGrid(grid);
    ct->allocate();
    {
        // CT/ED flat index convention. `Grid::patientToVoxel` returns ijk with ijk[0] along the
        // patient y axis, but the CT volume is stored DICOM row-major:
        //     flat = ijk[0] * dims[1] + ijk[1] + ijk[2] * dims[0] * dims[1]
        // That is what `DicomImporter` writes (row * cols + col + slice * rows * cols), what
        // `SiddonRayTracer::trace` and `CudaRayTracer` read, and what `PlanAnalysis::computeStats`
        // decodes structure indices with. It is NOT the dose-grid order (`DoseMatrix::at` is
        // ijk[0] + ijk[1] * dims[0] + ijk[2] * dims[0] * dims[1]), and the two differ whenever the
        // volume is not uniform. `WaterPhantom` fills its CT in dose-grid order, which is harmless
        // there only because its phantom is homogeneous; a slab written that way is read back as
        // lateral bands and the central axis never sees the heterogeneity.
        int16_t* hu = ct->data();
        for (size_t k = 0; k < nz; ++k)
            for (size_t j = 0; j < nx; ++j) {
                // Grid index 1 is patient x (index 0 is y/depth, index 2 is z), so the lateral
                // coordinate of column j is origin[0] + j*res. Getting this wrong silently turns a
                // lateral mask into a depth mask and the phantom still looks plausible.
                const double x = origin[0] + j * res;
                for (size_t i = 0; i < ny; ++i) {
                    const double depth = origin[1] + i * res + cfg.isocenterDepthMm;  // mm below surface
                    int value = 0;  // water, also what lies past the configured stack
                    for (size_t l = 0; l < cfg.layers.size(); ++l) {
                        const SlabLayer& layer = cfg.layers[l];
                        if (depth >= bounds[l] && depth < bounds[l + 1]) {
                            if (x >= layer.xMinMm && x < layer.xMaxMm) value = layer.hu;
                            break;
                        }
                    }
                    hu[i * nx + j + k * ny * nx] = static_cast<int16_t>(value);
                }
            }
    }

    // Target box centred on the isocenter, cross-section equal to the field size (as in WaterPhantom).
    const double half = cfg.fieldSizeMm / 2.0;
    std::vector<size_t> targetVoxels;
    for (size_t k = 0; k < nz; ++k)
        for (size_t j = 0; j < nx; ++j)
            for (size_t i = 0; i < ny; ++i) {
                const double x = origin[0] + j * res, y = origin[1] + i * res, z = origin[2] + k * res;
                if (std::abs(x) <= half && std::abs(z) <= half && std::abs(y) <= 2.0 * res)
                    targetVoxels.push_back(i + j * ny + k * ny * nx);
            }
    if (targetVoxels.empty()) throw std::runtime_error("SlabPhantom: empty target");

    auto ptv = std::make_unique<Structure>();
    ptv->setName("PTV");
    ptv->setType("PTV");
    ptv->setVoxelIndices(targetVoxels);
    ptv->setPreRasterized(true);

    std::vector<size_t> bodyVoxels(nx * ny * nz);
    std::iota(bodyVoxels.begin(), bodyVoxels.end(), 0u);
    auto body = std::make_unique<Structure>();
    body->setName("BODY");
    body->setType("EXTERNAL");
    body->setVoxelIndices(bodyVoxels);
    body->setPreRasterized(true);

    auto structures = std::make_unique<StructureSet>();
    structures->addStructure(std::move(ptv));
    structures->addStructure(std::move(body));

    auto patient = std::make_shared<PatientData>();
    patient->setCTVolume(std::move(ct));
    patient->setStructureSet(std::move(structures));
    patient->convertHUtoED();

    PlanConfig pc;
    pc.deliveryMode = DeliveryMode::SMLC;
    pc.machineName = cfg.machineName;
    pc.bixelWidth = cfg.bixelWidthMm;
    pc.gantryAngles = {0.0};
    auto built = PlanBuilder::build(pc, patient);
    if (!built.stf) throw std::runtime_error("SlabPhantom: STF generation failed");

    DoseCalcPipelineOptions opts;
    opts.resolution = {res, res, res};
    // Every voxel of the phantom must carry a dose row: the depth-dose curve is read anywhere in
    // the slab, so the body-restricted model the planning default uses would return a compacted
    // vector. Same choice as WaterPhantom's default (excludeExternal = false).
    opts.excludeExternal = false;
    opts.fluencePixelMm = cfg.fluencePixelMm;
    auto result = DoseCalculationPipeline::run(*built.plan, *built.stf, *patient, opts);

    const auto* doseOp = dynamic_cast<const FluenceDoseOperator*>(result.doseOp.get());
    if (!doseOp) throw std::runtime_error("SlabPhantom: matrix-free dose operator missing");

    SlabPhantomResult out;
    out.layers = cfg.layers;
    out.resolutionMm = res;
    out.surfaceY = origin[1];
    out.dose = std::make_shared<DoseMatrix>();
    *out.dose = [&] {
        DoseMatrix m;
        m.setGrid(*result.doseGrid);
        m.allocate();
        const std::vector<double> d =
            doseOp->computeDose(std::vector<double>(doseOp->getNumBixels(), 1.0));
        if (d.size() != m.size())
            throw std::runtime_error("SlabPhantom: dose vector size " + std::to_string(d.size()) +
                                     " does not match the dose grid " + std::to_string(m.size()) +
                                     "; the model rows are restricted");
        std::copy_n(d.begin(), d.size(), m.data());
        return m;
    }();

    out.centralAxis = sampleDepthDose(*out.dose, 0.0, 0.0, out.surfaceY,
                                      out.surfaceY + cfg.depthMm, 1.0);
    out.welDepthMm.reserve(out.centralAxis.position.size());
    for (double y : out.centralAxis.position)
        out.welDepthMm.push_back(waterEquivalentDepth(cfg.layers, y - out.surfaceY, 0.0, res));

    return out;
}

namespace {

/// Linear interpolation of a monotonically increasing (position, value) curve; 0 outside the range.
double interpCurve(const std::vector<double>& pos, const std::vector<double>& val, double p) {
    if (pos.empty() || p < pos.front() || p > pos.back()) return 0.0;
    auto it = std::lower_bound(pos.begin(), pos.end(), p);
    if (it == pos.begin()) return val.front();
    if (it == pos.end()) return val.back();
    const size_t hi = static_cast<size_t>(it - pos.begin());
    const double f = (p - pos[hi - 1]) / (pos[hi] - pos[hi - 1]);
    return val[hi - 1] + f * (val[hi] - val[hi - 1]);
}

} // namespace

SlabComparison compareSlabAgainstWater(const SlabPhantomResult& slab,
                                       const SlabPhantomResult& water,
                                       double normalizeDepthMm,
                                       double sampleStepMm,
                                       double lowDoseFraction,
                                       double sadMm) {
    if (slab.layers.empty()) throw std::runtime_error("compareSlabAgainstWater: slab has no layers");
    if (slab.centralAxis.dose.size() < 20 || water.centralAxis.dose.size() < 20)
        throw std::runtime_error("compareSlabAgainstWater: curves too short");

    SlabComparison out;
    out.normalizeDepthMm = normalizeDepthMm;
    out.sadMm = sadMm;
    // Source-to-surface distance: the source sits at y = -SAD, the surface at y = surfaceY.
    const double ssd = sadMm + slab.surfaceY;
    if (!(ssd > 0.0)) throw std::runtime_error("compareSlabAgainstWater: non-positive SSD");

    // First and last depth at which the central-axis material differs from water. `interfaceDepthMm`
    // is where the first heterogeneity begins (NOT simply the first layer's thickness, which is
    // water in the standard water/slab/water stack); `lastInterface` is where the last one ends, so
    // past it both phantoms are pure water and only the accumulated WEL difference remains.
    out.interfaceDepthMm = 0.0;
    double lastInterface = 0.0;
    {
        double depth = 0.0;
        bool seenFirst = false;
        for (const auto& layer : slab.layers) {
            const bool onAxis = layer.hu != SlabPhantom::kHuWater &&
                                0.0 >= layer.xMinMm && 0.0 < layer.xMaxMm;
            if (onAxis) {
                if (!seenFirst) { out.interfaceDepthMm = depth; seenFirst = true; }
                lastInterface = depth + layer.thicknessMm;
            }
            depth += layer.thicknessMm;
        }
        if (!seenFirst) throw std::runtime_error("compareSlabAgainstWater: no heterogeneity on the central axis");
    }

    // Normalise both curves to their own dose at a depth upstream of the first interface (where
    // the machine output is defined in water), so the comparison is about shape, not output.
    // Normalising at dmax instead would let a slab whose distal dose exceeds dmax shift every point.
    auto normalise = [&](const DoseCurve& c, double surfaceY) {
        const double ref = interpCurve(c.position, c.dose, surfaceY + normalizeDepthMm);
        if (!(ref > 0.0)) throw std::runtime_error("compareSlabAgainstWater: normalisation depth has no dose");
        std::vector<double> n(c.dose.size());
        for (size_t i = 0; i < c.dose.size(); ++i) n[i] = c.dose[i] / ref;
        return n;
    };
    const std::vector<double> slabN = normalise(slab.centralAxis, slab.surfaceY);
    const std::vector<double> waterN = normalise(water.centralAxis, water.surfaceY);

    const double d0 = slab.centralAxis.position.front() - slab.surfaceY;
    const double d1 = slab.centralAxis.position.back() - slab.surfaceY;
    for (double d = d0; d <= d1 + 1e-9; d += sampleStepMm) {
        const double wel = SlabPhantom::waterEquivalentDepth(slab.layers, d, 0.0, slab.resolutionMm);
        SlabComparison::Point p;
        p.depthMm = d;
        p.welMm = wel;
        p.slabDose = interpCurve(slab.centralAxis.position, slabN, d + slab.surfaceY);
        p.waterDoseAtWel = interpCurve(water.centralAxis.position, waterN, wel + water.surfaceY);
        p.ratio = p.waterDoseAtWel > 0.0 ? p.slabDose / p.waterDoseAtWel : 0.0;
        // Inverse-square-corrected ratio: the engine scales every voxel by (SAD/geoDist)^2 with
        // geoDist measured on the *geometric* depth, so that factor legitimately differs between a
        // slab and water at the same WEL. Dividing it out leaves the interface response itself.
        const double slabIq = p.slabDose * (ssd + d) * (ssd + d);
        const double watIq = p.waterDoseAtWel * (ssd + wel) * (ssd + wel);
        p.scatterFreeRatio = watIq > 0.0 ? slabIq / watIq : 0.0;
        if (p.slabDose > 0.0 && p.waterDoseAtWel > 0.0) out.points.push_back(p);
    }
    if (out.points.size() < 20) throw std::runtime_error("compareSlabAgainstWater: too few valid points");

    // Post-interface region that still carries signal in both curves. Without the low-dose cut the
    // deep tail, where both curves tend to zero, dominates the ratio with discretisation noise.
    std::vector<const SlabComparison::Point*> post;
    for (const auto& p : out.points) {
        if (p.depthMm < lastInterface + 5.0) continue;
        if (p.slabDose < lowDoseFraction || p.waterDoseAtWel < lowDoseFraction) continue;
        post.push_back(&p);
    }
    if (post.size() < 10) throw std::runtime_error("compareSlabAgainstWater: interface too deep for the grid");
    out.fitDepthMinMm = post.front()->depthMm;
    out.fitDepthMaxMm = post.back()->depthMm;

    out.expectedWelShiftMm =
        SlabPhantom::waterEquivalentDepth(slab.layers, d1, 0.0, slab.resolutionMm) - d1;

    // Fixed-order scan for the rigid shift minimising the SSE. Sequential by construction, so the
    // result is bit-reproducible; no OpenMP reduction is involved.
    double meanPost = 0.0;
    for (const auto* p : post) meanPost += p->slabDose;
    meanPost /= static_cast<double>(post.size());

    // Bracket derived from the geometry, not hard-coded: a thick low-density slab implies a large
    // WEL shift (a 100 mm lung slab is -70 mm), and a fixed +/-40 mm window would silently return
    // its own endpoint as the "best" fit. 20 mm of slack covers the inverse-square discrepancy.
    const double bracket = std::abs(out.expectedWelShiftMm) + 20.0;
    constexpr double kShiftStepMm = 0.05;

    double bestSse = std::numeric_limits<double>::max();
    out.bestShiftMm = 0.0;
    for (double shift = -bracket; shift <= bracket + 1e-9; shift += kShiftStepMm) {
        double sse = 0.0;
        for (const auto* p : post) {
            const double ref = interpCurve(water.centralAxis.position, waterN,
                                           p->depthMm + shift + water.surfaceY);
            if (ref <= 0.0) { sse = std::numeric_limits<double>::max(); break; }
            const double r = p->slabDose - ref;
            sse += r * r;
        }
        if (sse < bestSse) { bestSse = sse; out.bestShiftMm = shift; }
    }
    out.fitResidualFraction = meanPost > 0.0 ? std::sqrt(bestSse / static_cast<double>(post.size())) / meanPost : 0.0;

    out.maxRatioDeviation = 0.0;
    for (const auto* p : post) out.maxRatioDeviation = std::max(out.maxRatioDeviation, std::abs(p->ratio - 1.0));

    // Scatter-free statistics over the same post-interface window: what is left after the correct
    // inverse-square difference is removed is the interface response the model does not have.
    out.maxScatterFreeDeviation = 0.0;
    double sumSf = 0.0;
    for (const auto* p : post) {
        const double dev = p->scatterFreeRatio - 1.0;
        out.maxScatterFreeDeviation = std::max(out.maxScatterFreeDeviation, std::abs(dev));
        sumSf += dev;
    }
    out.meanScatterFreeDeviation = sumSf / static_cast<double>(post.size());

    return out;
}

} // namespace optirad
