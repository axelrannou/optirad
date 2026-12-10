#pragma once

#include "core/Beam.hpp"
#include "core/Machine.hpp"

#include <array>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

namespace optirad {

class CudaFluenceBackend;

enum class DoseComputeBackend {
    CPU,  ///< Test-only: builds the host-side model as the CPU-vs-CUDA reference. Production
          ///< surfaces reject it (CLI, GUI, FluenceDoseOperator, FinalDose maps it to Auto);
          ///< only FluenceModelOptions::allowCpuModelForTests accepts it. The legacy stored-Dij
          ///< engine that once recorded this backend was removed with M4.
    Auto,
    CUDA
};

struct FluenceModelOptions {
    /// Fluence pixel size in the isocenter plane (mm); snapped to an odd multiple of the 0.5 mm kernel grid.
    double pixelMm = 1.5;
    DoseComputeBackend backend = DoseComputeBackend::Auto;
    /// Explicit opt-in required to build a host-only model with backend == CPU. Only the
    /// CPU-vs-CUDA reference tests set it; anything else must fail loudly (CUDA is required).
    bool allowCpuModelForTests = false;
    size_t gpuMemoryBudgetMiB = 0;
    /// Cover the dose domain of calculateDoseDirect: every voxel of the external body (not just the
    /// structures and the sampled lattice). The model then reports hasAllRows() even though the mask
    /// still excludes voxels outside the body (where the direct dose is zero too), so the final dose
    /// of a plan is the device-side gather instead of a full ray re-trace.
    bool coverFullDomain = false;
    /// Build the CUDA backend without the adjoint-only structures: no device scatter CSR and, in
    /// streamed mode, no retained host record copy (the per-call upload reads the model's own
    /// voxel-ordered records instead). Any gradient call on such a model throws std::logic_error.
    /// The gather is bitwise identical to the full model, so only the delivered-dose path
    /// (computeDomainCoveredFinalDose, which never computes gradients) may set it; the DAO path
    /// keeps the default false.
    bool forwardOnly = false;
};

/// Matrix-free pencil beam dose: no Dij is stored.
///
/// The Bortfeld engine is separable, d(v) = sum_k D_k(radDepth_v) * (F (*) K_k)(x_v, z_v), where F is a beam's
/// fluence image and K_k the lateral kernel. Per beam only the voxel geometry is kept (24 B per voxel); the
/// convolution is done with an FFT on every evaluation. This requires divergent bixels
/// (DoseCalcOptions::divergentBixels), the only geometry in which the lateral kernel is shift-invariant.
///
/// Fluence images are n x n floats, row = beam-space Z, column = beam-space X, pixel (n/2, n/2) on the beam axis.
/// Built by PencilBeamEngine::buildFluenceModel(); const methods are thread-safe.
class FluenceDoseModel {
public:
    struct VoxelRecord {
        uint32_t voxel;       // dose-grid voxel index
        float fx, fz;         // pixel coordinates of the voxel projected onto the isocenter plane
        float d[3];           // depth-dose of each kernel component times the inverse-square factor
    };

    FluenceDoseModel(size_t numVoxels, size_t imageSize, double pixelMm, double bixelBoxMm);

    /// Lateral kernel tables on the pixel lattice, (tableSize x tableSize), tableSize odd, centred.
    void addKernel(size_t kernelIdx, const std::array<std::vector<double>, 3>& table, size_t tableSize);
    bool hasKernel(size_t kernelIdx) const { return m_kernelSlot.count(kernelIdx) != 0; }
    /// Number of distinct kernel entries the assembled beams reference.
    size_t kernelCount() const { return m_kernelSlot.size(); }
    void addBeam(size_t kernelIdx, std::vector<VoxelRecord> records);

    size_t numBeams() const { return m_beams.size(); }
    size_t numVoxels() const { return m_numVoxels; }
    size_t imageSize() const { return m_n; }
    size_t imagePixels() const { return m_n * m_n; }
    double pixelMm() const { return m_pixel; }
    size_t memoryBytes() const;
    /// Attach the CUDA backend. CUDA is a hard requirement for dose calculation: any failure
    /// (no device, budget too small) throws with the memory numbers; the model never silently
    /// keeps a CPU-only state. The CPU FFT paths below remain compiled and callable so tests can
    /// use them as the reference implementation; production entry points go through
    /// FluenceDoseOperator, which refuses a model without this backend.
    /// forwardOnly skips the adjoint-only device scatter CSR and the streamed-mode host record
    /// copy; gradients then throw std::logic_error (see FluenceModelOptions::forwardOnly). On
    /// success the host kernel spectra are released (they live on the device now), so the CPU
    /// reference paths stop working on this model and CUDA cannot be re-enabled on it.
    void enableCuda(size_t memoryBudgetBytes = 0, bool forwardOnly = false);
    bool usesCuda() const { return m_cuda != nullptr; }
    /// True once the host kernel spectra have been released after the CUDA upload; the CPU
    /// reference paths (addBeamDose/beamGradient) then throw instead of reading empty tables.
    bool hostSpectraReleased() const { return m_spectraReleased; }
    size_t cudaMemoryBytes() const;
    bool cudaGeometryResident() const;

    /// Pixel coordinate (fractional) of a BEV isocenter-plane position in mm.
    double toPixel(double mm) const { return mm / m_pixel + static_cast<double>(m_n / 2); }

    /// Fluence image of a beam's bixel weights: every bixel is a box of the bixel width, weighted by its
    /// area coverage of each pixel. `weights` points at the beam's first bixel.
    void rasterizeBixels(const Beam& beam, const double* weights, std::vector<float>& image) const;

    /// Adjoint of rasterizeBixels: out[bixel] += sum over pixels of area coverage x image. `out` points at the
    /// beam's first bixel.
    void gatherBixels(const Beam& beam, const std::vector<float>& image, double* out) const;

    /// Off-axis primary fluence of the machine (FFF); bixel weights are scaled by it before rasterization.
    void setPrimaryFluence(bool enabled, std::vector<std::array<double, 2>> profile) {
        m_profile.useCustomPrimaryFluence = enabled;
        m_profile.primaryFluence = std::move(profile);
    }
    double relativeFluence(double radiusMm) const { return m_profile.relativeFluence(radiusMm); }
    bool hasPrimaryFluence() const { return m_profile.useCustomPrimaryFluence && !m_profile.primaryFluence.empty(); }

    /// Voxels (rows) the model covers; empty = all.
    void setComputedRows(std::vector<uint8_t> mask) { m_rowMask = std::move(mask); }
    const std::vector<uint8_t>& computedRows() const { return m_rowMask; }
    /// True when the model covers the whole dose domain (the external body), i.e. its computeDose
    /// equals a direct calculation over the same weights; see FluenceModelOptions::coverFullDomain.
    bool coversDoseDomain() const { return m_coversDoseDomain; }
    void setCoversDoseDomain(bool v) { m_coversDoseDomain = v; }
    /// The model's dose is complete over the dose domain (no rows outside it carry dose).
    bool hasAllRows() const { return m_rowMask.empty() || m_coversDoseDomain; }

    /// Whether the voxel collection skipped external-body-only voxels (DoseCalcOptions::excludeExternal
    /// at build time); reported back through FluenceDoseOperator::engineOptions().
    bool excludesExternal() const { return m_excludeExternal; }
    void setExcludesExternal(bool v) { m_excludeExternal = v; }

    /// dose[v] += sum of the beam's dose at voxel v. `fluence` has imagePixels() entries.
    void addBeamDose(size_t beam, const std::vector<float>& fluence, double* dose) const;

    /// FNV-1a hash over the beams' kernel slots and record bytes, in beam order. Lets a caller verify
    /// that a parallel record build produced records bitwise identical to a serial one. Does not
    /// fingerprint the kernel table contents, only the per-beam slot assignment.
    uint64_t recordHash() const;

    /// Adjoint of addBeamDose: fluenceGrad = A^T voxelGrad (imagePixels() entries).
    void beamGradient(size_t beam, const double* voxelGrad, std::vector<float>& fluenceGrad) const;

    /// Dose of all beams (OpenMP over beams); an empty fluence image skips the beam.
    std::vector<double> computeDose(const std::vector<std::vector<float>>& fluence) const;

    /// Gradient images of all beams for a voxel gradient (OpenMP over beams).
    std::vector<std::vector<float>> computeGradient(const std::vector<double>& voxelGrad) const;

private:
    friend class CudaFluenceBackend;
    friend class FluenceDoseOperator;
    std::shared_ptr<CudaFluenceBackend> m_cuda;
    struct Spectrum { std::array<std::vector<double>, 3> re, im; };

    size_t m_numVoxels;
    size_t m_n;
    double m_pixel;
    double m_boxMm;
    std::unordered_map<size_t, size_t> m_kernelSlot;
    std::vector<Spectrum> m_spectra;
    // Records are shared-ownership so the CUDA backend can hold the voxel-ordered copy that the
    // model itself uses (forwardOnly streamed mode) without a second host copy, and so a copied or
    // moved model keeps pointing at the same record bytes.
    struct BeamRecords { size_t kernelSlot; std::shared_ptr<const std::vector<VoxelRecord>> records; };
    std::vector<BeamRecords> m_beams;
    std::vector<uint8_t> m_rowMask;
    bool m_coversDoseDomain = false;
    bool m_excludeExternal = true;   // DoseCalcOptions::excludeExternal at build time
    bool m_spectraReleased = false;  // host spectra freed after the CUDA upload (F3)
    MachineData m_profile;
};

} // namespace optirad
