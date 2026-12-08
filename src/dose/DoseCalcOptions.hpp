#pragma once

namespace optirad {

/**
 * Options for dose calculation.
 *
 * Controls the voxel selection and parallelism of the matrix-free pencil beam paths
 * (fluence model build and direct CUDA dose).
 */
struct DoseCalcOptions {
    bool gpuRayTracing = false;
    bool requireGpuRayTracing = false;

    /// Skip voxels that belong only to the external/body structure (saves memory).
    /// Dose there is only available on a coarse lattice; use calculateDoseDirect() or a
    /// domain-covered fluence model for the full cube.
    bool excludeExternal = true;

    /// With excludeExternal, keep every n-th voxel (per axis) of the body so dose-wide terms such as the
    /// normal tissue objective still see the dose outside the structures. 1 = keep none.
    /// Fixed at the default: no pipeline, CLI, or GUI surface exposes a setter, so callers always
    /// get step 3. Change it here (or wire a UI option) if the sampling lattice ever needs tuning.
    int externalSampleStep = 3;

    /// Bixels diverge from the source (a voxel is projected onto the isocenter plane before the ray position is
    /// subtracted). false keeps bixels parallel to the beam axis (wrong geometry; only the direct-dose path
    /// honors it, and buildFluenceModel forces true since FluenceDoseModel requires divergent bixels).
    bool divergentBixels = true;

    /// Number of OpenMP threads. 0 = use all available (default).
    int numThreads = 0;
};

} // namespace optirad
