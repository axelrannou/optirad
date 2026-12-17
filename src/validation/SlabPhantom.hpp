#pragma once

#include "dose/DoseMatrix.hpp"
#include "validation/WaterPhantom.hpp"
#include <limits>
#include <memory>
#include <string>
#include <vector>

namespace optirad {

/// Voxel size the slab harness uses unless configured otherwise. Shared by `SlabPhantomConfig` and
/// the water-equivalent-depth maths, which must quantise to the same grid the CT is built on.
inline constexpr double kSlabDefaultResolutionMm = 2.5;

/**
 * One slab of the phantom: a depth range, a density, and an optional lateral extent.
 *
 * `hu` is any int16 Hounsfield value, not only a knot of the HU->RED map: the density comes from
 * `PatientData::relativeElectronDensity`, so a layer can be specified the way real CT reports it
 * (a lung median near HU -812, a rib at HU 243 - the values the anatomy cases in
 * `test_slab_phantom.cpp` use).
 *
 * `xMinMm`/`xMaxMm` are patient x in mm (the beam axis is at x = 0). Left at their defaults the
 * layer spans the whole field, which is the classic laterally uniform slab. Restricting them makes
 * the phantom laterally INHOMOGENEOUS: the radiological depth then varies with x, so a lateral
 * profile genuinely probes the model's density response instead of being density-independent by
 * construction.
 *
 * Layers are applied in list order and a later layer wins where they overlap, so a narrow column
 * is written as a full-width layer followed by the restricted one.
 */
struct SlabLayer {
    double thicknessMm = 0.0;
    int hu = 0;   ///< Hounsfield units of the layer (any int16 value; see SlabPhantom::redOfHu)
    double xMinMm = -std::numeric_limits<double>::infinity();  ///< lateral start [mm, patient x]
    double xMaxMm = std::numeric_limits<double>::infinity();   ///< lateral end [mm, patient x]
};

struct SlabPhantomConfig {
    double resolutionMm      = kSlabDefaultResolutionMm;
    double fieldSizeMm       = 100.0;
    double bixelWidthMm      = 5.0;
    double isocenterDepthMm  = 100.0;   // SSD = SAD - isocenterDepthMm
    double lateralHalfSizeMm = 200.0;
    double depthMm           = 400.0;
    double fluencePixelMm    = 1.5;
    std::string machineName  = "Generic";

    /// Layers from the surface downward. Empty = homogeneous water.
    std::vector<SlabLayer> layers;
};

struct SlabPhantomResult {
    std::shared_ptr<DoseMatrix> dose;
    double surfaceY = 0.0;              // y of the phantom surface [mm]
    std::vector<SlabLayer> layers;      // as configured
    /// Voxel size the CT (and therefore the material boundaries) was built on [mm]. Carried in the
    /// result so `waterEquivalentDepth` can be replayed on a curve without re-deriving it.
    double resolutionMm = kSlabDefaultResolutionMm;

    /// Central-axis depth-dose sampled at (x, z) = (0, 0) from the surface to `depthMm`.
    DoseCurve centralAxis;

    /// Water-equivalent (radiological) depth [mm] at each `centralAxis.position`, i.e. the
    /// path length the primary depth-dose term actually sees.
    std::vector<double> welDepthMm;
};

/**
 * Layered slab phantom for heterogeneity characterisation.
 *
 * Geometry matches `WaterPhantom`: isocenter at the origin, single open square field from
 * gantry 0 (beam along +y), water surface at y = -isocenterDepthMm. Layers stack from the
 * surface downward, so `layers[0]` starts at the surface. An empty layer list reproduces the
 * homogeneous water phantom exactly (same CT, same grid, same structures), which is what makes
 * the homogeneous-reduction check in the test suite a real gate.
 *
 * Densities are Hounsfield units converted by `PatientData::relativeElectronDensity`, the same
 * curve the engine applies to the CT, so any HU the phantom carries is expressed the way real
 * anatomy is. Status of that curve: docs/core.md, "HU -> Electron Density Conversion".
 * kHuWater/kHuLung/kHuBone are its knots, provided because they are exact.
 */
class SlabPhantom {
public:
    /// Hounsfield knots of the codebase HU->RED map (`PatientData::relativeElectronDensity`).
    static constexpr int kHuWater = 0;      // RED 1.000
    static constexpr int kHuLung  = -700;   // RED 0.300
    static constexpr int kHuBone  = 1000;   // RED 1.400

    /// Relative electron density of a configured HU under the codebase HU->RED map. A pass-through
    /// to the engine's own curve, so it accepts any HU and cannot disagree with the dose calculation.
    static double redOfHu(int hu);

    /// Throws on failure.
    static SlabPhantomResult compute(const SlabPhantomConfig& config = {});

    /// Water-equivalent depth [mm] at geometric depth `depthMm` below the surface, on the lateral
    /// line `xMm` (default: the central axis). Layers whose [xMinMm, xMaxMm) range excludes `xMm`
    /// do not contribute, so a restricted layer reads as water along an unaffected line.
    ///
    /// `resolutionMm` is the voxel size the phantom is built on. The engine assigns each voxel the
    /// material of the layer containing its depth START, so a layer whose boundaries leave that grid
    /// is quantised to it; the expected WEL must integrate the quantised thickness or it predicts a
    /// phantom the engine never built. Pass <= 0 to get the nominal (unquantised) thicknesses.
    static double waterEquivalentDepth(const std::vector<SlabLayer>& layers, double depthMm,
                                       double xMm = 0.0,
                                       double resolutionMm = kSlabDefaultResolutionMm);

    /// Thickness [mm] layer `index` actually occupies after the voxel grid quantises it, i.e. the
    /// path length the engine sees on a line covered by that layer. Equal to the nominal thickness
    /// whenever the fill's voxel assignment and `ceil(boundary / resolutionMm)` agree - the exact
    /// condition is stated at `snapUp` in SlabPhantom.cpp. Public because a WEL deviation is only
    /// attributable to a boundary if the per-layer thickness can be stated on its own;
    /// `waterEquivalentDepth` is its only production caller.
    static double quantisedLayerThickness(const std::vector<SlabLayer>& layers, size_t index,
                                          double resolutionMm = kSlabDefaultResolutionMm);
};

/**
 * Characterisation of a slab depth-dose curve against a homogeneous-water curve.
 *
 * This measures how the pencil-beam model responds to a density interface; it is NOT a
 * comparison against Monte Carlo and must not be reported as validation. See
 * `docs/dose.md#slab-heterogeneity-characterisation`.
 */
struct SlabComparison {
    struct Point {
        double depthMm = 0.0;        // geometric depth below the surface
        double welMm = 0.0;          // water-equivalent depth of the slab path
        double slabDose = 0.0;       // dose on the slab central axis
        double waterDoseAtWel = 0.0; // homogeneous-water dose at the same WEL depth
        double ratio = 0.0;          // slabDose / waterDoseAtWel (1.0 = pure WEL scaling)
        /// Same ratio after dividing out inverse square on the geometric depth.
        double scatterFreeRatio = 0.0;
    };

    std::vector<Point> points;

    /// Depth [mm] both curves were normalised at (upstream of the interface, see below).
    double normalizeDepthMm = 0.0;
    /// Best rigid depth shift [mm] of the water curve onto the slab curve over the post-interface
    /// region (least squares over a fixed scan grid; deterministic, no thread dependence).
    double bestShiftMm = 0.0;
    /// WEL shift the slab geometry implies: WEL(d) - d, evaluated past the last interface.
    double expectedWelShiftMm = 0.0;
    /// Residual of that fit as a fraction of the mean post-interface dose.
    double fitResidualFraction = 0.0;
    /// Maximum |ratio - 1| over the post-interface points (the deviation the WEL shift cannot explain).
    double maxRatioDeviation = 0.0;

    /// Maximum |Point::scatterFreeRatio - 1| over the post-interface points.
    double maxScatterFreeDeviation = 0.0;
    /// Mean signed scatterFreeRatio - 1 over the post-interface region (sign = direction of error).
    double meanScatterFreeDeviation = 0.0;

    /// Depth of the first layer boundary [mm below the surface].
    double interfaceDepthMm = 0.0;
    /// Source-to-axis distance used for the inverse-square normalisation [mm].
    double sadMm = 0.0;
    /// Depth range the fit and the ratio statistics cover.
    double fitDepthMinMm = 0.0, fitDepthMaxMm = 0.0;
};

/**
 * Compares a slab central-axis curve against a homogeneous-water curve. `slab.layers` must contain
 * at least one non-water layer.
 *
 * Both curves are normalised to their own dose at `normalizeDepthMm`, which must lie upstream of
 * the first interface: the machine output is defined in water, and normalising at dmax would let a
 * slab whose distal dose exceeds dmax shift the whole curve. Points are then compared as
 * slab(d) / water(WEL(d)).
 *
 * The fit and the ratio statistics cover the post-interface region only, and only where both
 * curves still carry signal (>= `lowDoseFraction` of the normalisation value). Without that cut the
 * deep tail - where both curves tend to zero - dominates the ratio with noise.
 */
SlabComparison compareSlabAgainstWater(const SlabPhantomResult& slab,
                                       const SlabPhantomResult& water,
                                       double normalizeDepthMm = 30.0,
                                       double sampleStepMm = 1.0,
                                       double lowDoseFraction = 0.10,
                                       double sadMm = 1000.0);

} // namespace optirad
