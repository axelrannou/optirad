#pragma once

#include "core/PatientData.hpp"
#include "dose/DoseMatrix.hpp"
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace optirad {

/// Homogeneous water phantom with a single open square field from gantry 0 (beam along +y).
/// Coordinates: isocenter at the origin, water surface at y = -isocenterDepthMm.
struct WaterPhantomConfig {
    double resolutionMm       = 2.5;    // CT and dose grid spacing
    double fieldSizeMm        = 100.0;  // square field at isocenter
    double bixelWidthMm       = 5.0;
    double isocenterDepthMm   = 100.0;  // SSD = SAD - isocenterDepthMm
    double lateralHalfSizeMm  = 200.0;
    double depthMm            = 400.0;
    std::string machineName   = "Generic";

    /// Bixel weight as a function of the bixel centre (x, z) at the isocenter plane [mm].
    /// One dose is computed per entry from the same matrix-free model. Empty = uniform weights of 1.
    std::vector<std::function<double(double, double)>> fluences;

    bool excludeExternal = false;   // model rows only for the target (body skipped), as in the planning default
    bool computeDirect   = false;   // also compute each fluence with calculateDoseDirect()
    double fluencePixelMm = 1.5;    // matrix-free fluence pixel size
};

struct WaterPhantomResult {
    std::shared_ptr<DoseMatrix> dose;                  // first entry of `doses`
    std::vector<std::shared_ptr<DoseMatrix>> doses;    // one per configured fluence
    double surfaceY = 0.0;                             // y of the water surface [mm]
    std::vector<std::shared_ptr<DoseMatrix>> directDoses;  // empty unless computeDirect
    bool doseHasAllRows = true;                        // the matrix-free model covers every voxel
    size_t modelMemoryBytes = 0;                       // host-side size of the fluence model
    double modelSeconds = 0.0;                         // model build time
};

class WaterPhantom {
public:
    /// Throws on failure.
    static WaterPhantomResult compute(const WaterPhantomConfig& config = {});

    /// Water cube centred on the isocenter (origin) with a cubic PTV at its centre, for arcs and other
    /// multi-angle tests. Grid and CT spacing are `resolutionMm`; extents are +-halfSizeMm / +-targetHalfMm.
    static std::shared_ptr<PatientData> buildCentredPatient(double resolutionMm, double halfSizeMm,
                                                            double targetHalfMm);
};

/// A sampled 1D curve: position along the sampled axis [mm] and dose.
struct DoseCurve {
    std::vector<double> position;
    std::vector<double> dose;
};

/// Dose sampled along y (depth) at fixed lateral (x, z), from yStart to yEnd with the given step.
DoseCurve sampleDepthDose(const DoseMatrix& dose, double x, double z,
                          double yStart, double yEnd, double stepMm);

/// Dose sampled along x at fixed (y, z), from xStart to xEnd with the given step.
DoseCurve sampleProfileX(const DoseMatrix& dose, double y, double z,
                         double xStart, double xEnd, double stepMm);

} // namespace optirad
