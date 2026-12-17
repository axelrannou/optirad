#include "PencilBeamEngine.hpp"
#include "../CudaDeviceScheduling.hpp"
#include "../CudaRayTracer.hpp"
#include "../CudaDirectDose.hpp"
#include "../SiddonRayTracer.hpp"
#include "../SSDCalculator.hpp"
#include "../RadDepthCalculator.hpp"
#include "utils/Logger.hpp"
#include "geometry/StructureSet.hpp"
#include "geometry/Structure.hpp"
#include "geometry/Volume.hpp"

#include <cmath>
#include <algorithm>
#include <memory>
#include <numeric>
#include <chrono>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <unordered_set>
#include <sstream>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace optirad {

std::string PencilBeamEngine::getName() const {
    return "PencilBeam";
}

// ────────────────────────────────────────────────
// initDoseCalc: cache machine data and set up parameters
// ────────────────────────────────────────────────
void PencilBeamEngine::initDoseCalc(const Plan& plan, const Grid& doseGrid,
                                    const PatientData& patientData) {
    const auto& machine = plan.getMachine();
    const auto& data = machine.getData();
    const auto& meta = machine.getMeta();

    // The machine's HU->RED curve, not the code's, is what this calculation doses on. Applied here
    // rather than at plan-build time because a plan can be re-pointed at another machine without the
    // patient being re-imported, and this is the one point every dose path passes through. It is a
    // no-op when the volume already carries the curve, which is the case for every machine file that
    // omits the key - so the shipped behaviour, and its numbers, are untouched.
    //
    // Must stay ahead of initBeam, which is where the density is first read: the CUDA tracer is
    // built there from getEDVolume()->data() and keeps its device copy for the whole calculation.
    patientData.applyElectronDensityCurve(data.huToRed);

    // A CT with no electron-density volume doses as water: initBeam falls back to geometric
    // radiological depths and SSD = SAD. Warn here, not there - initBeam runs once per beam inside
    // an OpenMP region, so the line would repeat per beam and a "already warned" flag set there
    // would be a data race. This point is single-threaded and precedes every initBeam call:
    // initBeam is private and both of its callers reach it only after here.
    if (patientData.hasValidCT() && !patientData.getEDVolume())
        Logger::warn("PencilBeamEngine: this patient has a CT but no electron-density volume, so the "
            "dose is calculated as water - radiological depths are geometric and SSD = SAD, with no "
            "attenuation contrast anywhere. Check that the CT loaded and that the HU->RED conversion ran.");

    m_betas = data.betas;
    m_mu = data.m;
    m_SAD = meta.SAD;
    m_penumbraFWHM = data.penumbraFWHMatIso;
    m_kernelPos = data.kernelPos;
    m_kernelEntries = data.kernel;
    m_beamModel = MachineData{};
    m_beamModel.useCustomPrimaryFluence = data.useCustomPrimaryFluence;
    m_beamModel.primaryFluence = data.primaryFluence;
    m_beamModel.extraAttenuation = data.extraAttenuation;
    m_beamModel.extraAttenuationRefDepth = data.extraAttenuationRefDepth;
    m_beamModel.outputCGyPerMU = data.outputCGyPerMU;

    // Store full kernel extent (for convolution grid)
    if (!m_kernelPos.empty()) {
        m_kernelCutOff = m_kernelPos.back();
    } else {
        m_kernelCutOff = 50.0;
    }

    // Effective lateral cutoff: geometric cutoff + field width diagonal contribution
    // Matches matRad: effectiveLateralCutOff = geometricLateralCutOff + fieldWidth/sqrt(2)
    m_lateralCutOff = m_geometricLateralCutOff + m_bixelWidth / std::sqrt(2.0);

    // Kernel data or bixel width may have changed since the last call.
    m_kernelCache.clear();
    m_cudaRayTracer.reset();

    Logger::info("PencilBeamEngine init: betas=[" +
        std::to_string(m_betas[0]) + "," + std::to_string(m_betas[1]) + "," + std::to_string(m_betas[2]) +
        "], mu=" + std::to_string(m_mu) +
        ", SAD=" + std::to_string(m_SAD) +
        ", penumbraFWHM=" + std::to_string(m_penumbraFWHM) +
        ", kernelEntries=" + std::to_string(m_kernelEntries.size()) +
        ", kernelCutOff=" + std::to_string(m_kernelCutOff) +
        ", geometricLateralCutOff=" + std::to_string(m_geometricLateralCutOff) +
        ", effectiveLateralCutOff=" + std::to_string(m_lateralCutOff));
}

// ────────────────────────────────────────────────
// initBeam: per-beam setup (rotate voxels to BEV, compute rad depths, SSD, kernel interpolators)
// ────────────────────────────────────────────────
PencilBeamEngine::BeamData PencilBeamEngine::initBeam(
    const Beam& beam,
    const PatientData& patientData,
    const Grid& doseGrid,
    const std::vector<size_t>& allVoxelIndices,
    bool buildKernels)
{
    BeamData bd;

    auto dims = doseGrid.getDimensions();
    size_t nx = dims[0], ny = dims[1];

    // Get rotation matrix: LPS → BEV
    Mat3 rotMat = beam.getBeamRotationMatrix();
    Mat3 rotMatInv = transpose(rotMat); // BEV → LPS (rotation matrices are orthogonal)

    Vec3 iso = beam.getIsocenter();
    Vec3 sourcePoint = beam.getSourcePoint();

    // Electron density data
    const double* edData = nullptr;
    if (patientData.getEDVolume()) {
        edData = patientData.getEDVolume()->data();
    }
    const auto& ctGrid = patientData.getGrid();

    // 1. Rotate all voxels to BEV and compute geometric distances
    const size_t nVox = allVoxelIndices.size();
    bd.bevCoords.resize(nVox);
    bd.geoDistances.resize(nVox);
    bd.voxelIndices.resize(nVox);

    #pragma omp parallel for schedule(static)
    for (size_t i = 0; i < nVox; ++i) {
        size_t idx = allVoxelIndices[i];

        // Convert flat index to ijk
        size_t iz = idx / (nx * ny);
        size_t rem = idx % (nx * ny);
        size_t iy = rem / nx;
        size_t ix = rem % nx;

        Vec3 lps = doseGrid.voxelToPatient({
            static_cast<double>(ix), static_cast<double>(iy), static_cast<double>(iz)});

        // Translate to isocenter-centered coordinates then rotate
        Vec3 centered = vecSub(lps, iso);
        Vec3 bev = rotMatInv * centered;

        // Geometric distance from source to voxel
        Vec3 srcToVox = vecSub(lps, sourcePoint);
        double geoDist = norm(srcToVox);

        bd.voxelIndices[i] = idx;
        bd.bevCoords[i] = bev;
        bd.geoDistances[i] = geoDist;
    }

    // 1b. Beam-level pre-filter: only keep voxels within reach of ANY ray in this beam.
    // The beam field spans from the outermost ray positions, so the effective beam-level
    // cutoff is: maxRayOffset + lateralCutOff (projected at isocenter plane).
    // This matches matRad's implicit filtering from matRad_rayTracing coverage.
    {
        // Compute maximum ray offset from beam axis at isocenter plane
        double maxRayOffset = 0.0;
        for (size_t r = 0; r < beam.getNumOfRays(); ++r) {
            const auto* ray = beam.getRay(r);
            if (!ray) continue;
            Vec3 rp = ray->getRayPosBev();
            double rayOff = std::sqrt(rp[0] * rp[0] + rp[2] * rp[2]);
            if (rayOff > maxRayOffset) maxRayOffset = rayOff;
        }
        double beamCutoff = maxRayOffset + m_lateralCutOff;
        double cutoffRatioSq = (beamCutoff / m_SAD) * (beamCutoff / m_SAD);

        size_t writeIdx = 0;
        for (size_t i = 0; i < nVox; ++i) {
            const Vec3& bev = bd.bevCoords[i];
            double depth = m_SAD + bev[1]; // distance from source along beam direction
            if (depth > 1.0) {
                double latDistSq = bev[0] * bev[0] + bev[2] * bev[2];
                if (latDistSq <= cutoffRatioSq * depth * depth) {
                    if (writeIdx != i) {
                        bd.bevCoords[writeIdx] = bd.bevCoords[i];
                        bd.geoDistances[writeIdx] = bd.geoDistances[i];
                        bd.voxelIndices[writeIdx] = bd.voxelIndices[i];
                    }
                    writeIdx++;
                }
            }
        }
        bd.bevCoords.resize(writeIdx);
        bd.geoDistances.resize(writeIdx);
        bd.voxelIndices.resize(writeIdx);
    }

    // 2. Compute radiological depths via ray tracing (parallelised)
    const size_t nFiltered = bd.voxelIndices.size();
    bd.radDepths.resize(nFiltered, 0.0);

    if (edData) {
        bool tracedOnGpu = false;
#ifdef OPTIRAD_HAS_CUDA
        if (m_options.gpuRayTracing) {
            try {
                std::shared_ptr<CudaRayTracer> tracer;
                {
                    std::lock_guard<std::mutex> guard(m_rayTracerMutex);
                    if (!m_cudaRayTracer) {
                        m_cudaRayTracer = std::make_shared<CudaRayTracer>(ctGrid, edData);
                        Logger::info("PencilBeamEngine: CUDA radiological-depth tracing enabled");
                    }
                    tracer = m_cudaRayTracer;
                }
                std::vector<Vec3> targets;
                targets.reserve(nFiltered);
                for (size_t index : bd.voxelIndices) {
                    const size_t slice = index / (nx * ny), remainder = index % (nx * ny);
                    targets.push_back(doseGrid.voxelToPatient({static_cast<double>(remainder % nx),
                        static_cast<double>(remainder / nx), static_cast<double>(slice)}));
                }
                bd.radDepths = tracer->depths(sourcePoint, targets);
                tracedOnGpu = true;
            } catch (const std::exception& error) {
                // CUDA is a hard requirement: a failed GPU depth trace aborts the calculation,
                // it never silently continues with the (far slower) CPU Siddon trace.
                throw std::runtime_error("PencilBeamEngine: CUDA radiological-depth tracing failed; "
                    "OptiRad requires CUDA for dose calculation: " + std::string(error.what()));
            }
        }
#else
        if (m_options.gpuRayTracing)
            throw std::runtime_error("PencilBeamEngine: CUDA radiological-depth tracing requested but "
                "OptiRad was built without CUDA; OptiRad requires CUDA for dose calculation");
#endif
        // The CPU Siddon trace below only runs for the test-only CPU reference model
        // (gpuRayTracing == false, see FluenceModelOptions::allowCpuModelForTests); the production
        // matrix-free and direct paths always trace on GPU.
        if (!tracedOnGpu) {
        #pragma omp parallel for schedule(dynamic, 256)
        for (size_t i = 0; i < nFiltered; ++i) {
            size_t idx = bd.voxelIndices[i];
            size_t iz = idx / (nx * ny);
            size_t rem = idx % (nx * ny);
            size_t iy = rem / nx;
            size_t ix = rem % nx;
            Vec3 targetLPS = doseGrid.voxelToPatient({
                static_cast<double>(ix), static_cast<double>(iy), static_cast<double>(iz)});

            // Trace from source to targetLPS through CT-grid density
            auto rayDepths = SiddonRayTracer::traceRadDepth(sourcePoint, targetLPS, ctGrid, edData);
            if (!rayDepths.empty()) {
                bd.radDepths[i] = rayDepths.back().second; // cumulative depth at target
            }
        }
        }
    } else {
        // No ED data: assume water (rad depth = geometric depth along beam axis)
        for (size_t i = 0; i < bd.bevCoords.size(); ++i) {
            // In BEV, depth is along + Y axis: depth = SAD + bev_y
            bd.radDepths[i] = std::max(0.0, m_SAD + bd.bevCoords[i][1]);
        }
    }

    // 3. Compute SSDs per ray
    std::vector<Vec3> rayTargets;
    rayTargets.reserve(beam.getNumOfRays());
    for (size_t r = 0; r < beam.getNumOfRays(); ++r) {
        rayTargets.push_back(beam.getRay(r)->getTargetPoint());
    }

    if (edData) {
        bd.ssds = SSDCalculator::computeBeamSSDs(sourcePoint, rayTargets, ctGrid, edData);
    } else {
        bd.ssds.assign(beam.getNumOfRays(), m_SAD); // Default SSD
    }

    // 4. Select nearest SSD kernel and build 2D interpolators
    // Find mean SSD for this beam
    double meanSSD = 0.0;
    int validCount = 0;
    for (double ssd : bd.ssds) {
        if (ssd > 0) { meanSSD += ssd; validCount++; }
    }
    meanSSD = validCount > 0 ? meanSSD / validCount : m_SAD;

    // Find nearest kernel entry by SSD
    size_t bestKernelIdx = 0;
    double bestDist = std::numeric_limits<double>::max();
    for (size_t ki = 0; ki < m_kernelEntries.size(); ++ki) {
        double dist = std::abs(m_kernelEntries[ki].SSD - meanSSD);
        if (dist < bestDist) {
            bestDist = dist;
            bestKernelIdx = ki;
        }
    }

    const auto& selectedKernel = m_kernelEntries[bestKernelIdx];
    bd.kernelIdx = bestKernelIdx;
    if (!buildKernels) return bd;

    if (auto cached = m_kernelCache.find(bestKernelIdx); cached != m_kernelCache.end()) {
        for (int k = 0; k < 3; ++k) bd.kernelInterps[k] = cached->second[static_cast<size_t>(k)];
        return bd;
    }

    // ─── Build 2D kernel interpolators (matching matRad exactly) ───
    // matRad grid convention: -N*res : res : (N-1)*res  → 2N elements (even size)
    double res = m_convResolution;  // 0.5 mm
    double sigma = m_penumbraFWHM / std::sqrt(8.0 * std::log(2.0));

    // Grid limits (in units of res pixels)
    int fieldLimit = static_cast<int>(std::ceil(m_bixelWidth / (2.0 * res)));  // 7
    int gaussLimit = static_cast<int>(std::ceil(5.0 * sigma / res));           // 22
    int kernelLimit = static_cast<int>(std::ceil(m_kernelCutOff / res));       // 359
    int kernelConvLimit = fieldLimit + gaussLimit + kernelLimit;                // 388

    // Sizes (all even, matching matRad's 2*limit convention)
    size_t fieldN = static_cast<size_t>(std::floor(m_bixelWidth / res));       // 14
    size_t gaussConvN = static_cast<size_t>(2 * (fieldLimit + gaussLimit));     // 58
    size_t kernelN = static_cast<size_t>(2 * kernelLimit);                     // 718
    size_t kernelConvN = static_cast<size_t>(2 * kernelConvLimit);             // 776

    // Build Gaussian filter on grid: -gaussLimit*res : res : (gaussLimit-1)*res → 2*gaussLimit elements
    size_t gaussN = static_cast<size_t>(2 * gaussLimit);  // 44
    std::vector<double> gaussFilter(gaussN * gaussN, 0.0);
    double gaussNorm = 1.0 / (2.0 * M_PI * sigma * sigma / (res * res));
    for (size_t ri = 0; ri < gaussN; ++ri) {
        for (size_t ci = 0; ci < gaussN; ++ci) {
            double gx = (static_cast<double>(ri) - gaussLimit) * res;
            double gz = (static_cast<double>(ci) - gaussLimit) * res;
            gaussFilter[ri * gaussN + ci] = gaussNorm * std::exp(-(gx * gx + gz * gz) / (2.0 * sigma * sigma));
        }
    }

    // Build uniform fluence field: ones(fieldN, fieldN)
    std::vector<double> Fpre(fieldN * fieldN, 1.0);

    // Convolve fluence with Gaussian using FFT (pad to gaussConvN×gaussConvN)
    // Matches: Fpre = real(ifft2(fft2(Fpre,gaussConvN,gaussConvN).*fft2(gaussFilter,gaussConvN,gaussConvN)))
    Fpre = FFT2D::convolve2DPadded(Fpre, fieldN, fieldN, gaussFilter, gaussN, gaussN, gaussConvN);

    // Convolution output grid: -kernelConvLimit*res : res : (kernelConvLimit-1)*res
    double convGridMin = -static_cast<double>(kernelConvLimit) * res;
    double convGridMax = (static_cast<double>(kernelConvLimit) - 1.0) * res;

    // For each kernel component, create 2D convolved profile
    for (int k = 0; k < 3; ++k) {
        const auto& kernel1d = (k == 0) ? selectedKernel.kernel1 :
                               (k == 1) ? selectedKernel.kernel2 : selectedKernel.kernel3;

        if (kernel1d.empty() || m_kernelPos.empty()) {
            // Fallback: simple zero interpolator
            std::vector<double> kernData(kernelConvN * kernelConvN, 0.0);
            bd.kernelInterps[k].setGrid(convGridMin, convGridMax, kernelConvN,
                                         convGridMin, convGridMax, kernelConvN, kernData);
            continue;
        }

        // Interpolate 1D radial kernel onto 2D grid: kernelN×kernelN
        // Grid: -kernelLimit*res : res : (kernelLimit-1)*res
        std::vector<double> kernel2d(kernelN * kernelN, 0.0);
        for (size_t ri = 0; ri < kernelN; ++ri) {
            for (size_t ci = 0; ci < kernelN; ++ci) {
                double x = (static_cast<double>(ri) - kernelLimit) * res;
                double z = (static_cast<double>(ci) - kernelLimit) * res;
                double r = std::sqrt(x * x + z * z);

                // Linear interpolation on radial kernel (extrapolate to 0 outside range)
                double kVal = 0.0;
                if (r <= m_kernelPos.back()) {
                    size_t lo = 0;
                    for (size_t pi = 0; pi + 1 < m_kernelPos.size(); ++pi) {
                        if (m_kernelPos[pi + 1] >= r) { lo = pi; break; }
                    }
                    double t = 0.0;
                    if (lo + 1 < m_kernelPos.size() && m_kernelPos[lo + 1] != m_kernelPos[lo]) {
                        t = (r - m_kernelPos[lo]) / (m_kernelPos[lo + 1] - m_kernelPos[lo]);
                    }
                    t = std::clamp(t, 0.0, 1.0);
                    kVal = (1.0 - t) * kernel1d[lo] + t * kernel1d[std::min(lo + 1, kernel1d.size() - 1)];
                }
                kernel2d[ri * kernelN + ci] = kVal;
            }
        }

        // Convolve Fpre with kernel using FFT (pad to kernelConvN×kernelConvN)
        // This matches: convMx = real(ifft2(fft2(Fpre,kernelConvN,kernelConvN).*fft2(kernelMx,kernelConvN,kernelConvN)))
        auto kernelConv = FFT2D::convolve2DPadded(Fpre, gaussConvN, gaussConvN,
                                                    kernel2d, kernelN, kernelN, kernelConvN);

        bd.kernelInterps[k].setGrid(convGridMin, convGridMax, kernelConvN,
                                     convGridMin, convGridMax, kernelConvN, kernelConv);
    }

    m_kernelCache[bestKernelIdx] = {bd.kernelInterps[0], bd.kernelInterps[1], bd.kernelInterps[2]};
    return bd;
}

// ────────────────────────────────────────────────
// collectDoseVoxels: dose-grid voxels covered by the structures
// ────────────────────────────────────────────────
std::vector<size_t> PencilBeamEngine::collectDoseVoxels(
    const PatientData& patientData, const Grid& doseGrid, bool excludeExternal) const
{
    const auto& ctGrid = patientData.getGrid();
    const auto* structSet = patientData.getStructureSet();

    // mode: 0 = all structures, 1 = non-external only, 2 = external only
    auto gather = [&](int mode) {
        std::unordered_set<size_t> unique;
        if (structSet) {
            for (size_t s = 0; s < structSet->getCount(); ++s) {
                const auto* structure = structSet->getStructure(s);
                if (!structure) continue;
                if (mode == 1 && structure->isExternal()) continue;
                if (mode == 2 && !structure->isExternal()) continue;
                const auto& voxels = structure->getVoxelIndices();
                unique.insert(voxels.begin(), voxels.end());
            }
        }
        std::vector<size_t> ct(unique.begin(), unique.end());
        if (ct.empty()) return ct;

        // Union of both CT→dose mappings: ObjectiveBuilder uses mapVoxelIndices, so every voxel it can
        // reference must have a dose row; resampleMaskNearestToGrid alone misses boundary voxels.
        std::vector<size_t> voxels = Grid::resampleMaskNearestToGrid(ctGrid, doseGrid, ct);
        const auto forward = Grid::mapVoxelIndices(ctGrid, doseGrid, ct);
        voxels.insert(voxels.end(), forward.begin(), forward.end());
        std::sort(voxels.begin(), voxels.end());
        voxels.erase(std::unique(voxels.begin(), voxels.end()), voxels.end());
        return voxels;
    };

    std::vector<size_t> voxels = gather(excludeExternal ? 1 : 0);
    if (voxels.empty() && excludeExternal) {
        Logger::warn("PencilBeamEngine: no non-external structure voxels; including the external structure.");
        voxels = gather(0);
    } else if (excludeExternal && m_options.externalSampleStep > 1) {
        // Keep a coarse lattice of body voxels so global terms (the normal tissue objective) still
        // see the dose outside the structures.
        const auto dims = doseGrid.getDimensions();
        const size_t step = static_cast<size_t>(m_options.externalSampleStep);
        for (size_t idx : gather(2)) {
            const size_t i = idx % dims[0];
            const size_t j = (idx / dims[0]) % dims[1];
            const size_t k = idx / (dims[0] * dims[1]);
            if (i % step == 0 && j % step == 0 && k % step == 0) voxels.push_back(idx);
        }
        std::sort(voxels.begin(), voxels.end());
        voxels.erase(std::unique(voxels.begin(), voxels.end()), voxels.end());
    }
    if (voxels.empty()) {
        Logger::warn("PencilBeamEngine: No structure voxels found. Using all dose grid voxels.");
        voxels.resize(doseGrid.getNumVoxels());
        std::iota(voxels.begin(), voxels.end(), 0);
    }
    return voxels;
}

// ────────────────────────────────────────────────
// calculateDoseDirect: dose of a weight vector by direct CUDA ray deposition
// ────────────────────────────────────────────────
DoseMatrix PencilBeamEngine::calculateDoseDirect(
    const Plan& plan,
    const Stf& stf,
    const PatientData& patientData,
    const Grid& doseGrid,
    const std::vector<double>& weights)
{
#ifndef OPTIRAD_HAS_CUDA
    (void)plan; (void)stf; (void)patientData; (void)doseGrid; (void)weights;
    throw std::runtime_error("PencilBeamEngine: direct dose calculation requires CUDA, but OptiRad "
        "was built without CUDA support (OPTIRAD_ENABLE_CUDA=ON)");
#else
    const auto directStart = std::chrono::steady_clock::now();
    // Same safety net as buildFluenceModel: this path syncs on the device too.
    configureCudaDeviceScheduling();
    m_bixelWidth = plan.getStfProperties().bixelWidth;
    // Direct dose is CUDA-only: radiological depths must be traced on the device too, regardless
    // of the options the caller happened to configure (the CPU ray-deposition loop was removed).
    // Restore the caller's flags afterwards so a reused engine keeps its configured behaviour.
    const bool savedGpuRayTracing = m_options.gpuRayTracing;
    const bool savedRequireGpuRayTracing = m_options.requireGpuRayTracing;
    m_options.gpuRayTracing = true;
    m_options.requireGpuRayTracing = true;
    const auto optionGuard = std::shared_ptr<void>(nullptr, [this, savedGpuRayTracing,
        savedRequireGpuRayTracing](void*) {
        m_options.gpuRayTracing = savedGpuRayTracing;
        m_options.requireGpuRayTracing = savedRequireGpuRayTracing;
    });
    initDoseCalc(plan, doseGrid, patientData);

#ifdef _OPENMP
    if (m_options.numThreads > 0) omp_set_num_threads(m_options.numThreads);
#endif

    const std::vector<size_t> voxels = collectDoseVoxels(patientData, doseGrid, false);
    const size_t numVoxels = doseGrid.getNumVoxels();
    const size_t numBeams = stf.getCount();

    // The direct dose is CUDA-only: the CPU ray-deposition loop was removed with the silent
    // fallback, so a missing GPU (or a CUDA failure) aborts instead of degrading.
    std::unique_ptr<CudaDirectDose> gpuDose;
    try {
        gpuDose = std::make_unique<CudaDirectDose>(numVoxels);
        Logger::info("PencilBeamEngine: CUDA direct-dose deposition enabled");
    } catch (const std::exception& error) {
        throw std::runtime_error("PencilBeamEngine: CUDA direct-dose deposition failed; OptiRad "
            "requires CUDA for dose calculation: " + std::string(error.what()));
    }

    size_t beamStart = 0;
    for (size_t bi = 0; bi < numBeams; ++bi) {
        const auto* beam = stf.getBeam(bi);
        if (!beam) continue;
        const size_t numRays = beam->getNumOfRays();

        std::vector<size_t> rayBixelOff(numRays + 1, 0);
        for (size_t ri = 0; ri < numRays; ++ri) {
            const auto* ray = beam->getRay(ri);
            rayBixelOff[ri + 1] = rayBixelOff[ri] + (ray ? ray->getNumOfBixels() : 0);
        }
        const size_t thisBeamStart = beamStart;
        beamStart += rayBixelOff[numRays];

        if (m_cancelFlag && m_cancelFlag->load()) {
            Logger::warn("PencilBeamEngine: Cancelled by user.");
            break;
        }
        if (m_progressCallback) {
            m_progressCallback(static_cast<int>(bi), static_cast<int>(numBeams),
                "Beam " + std::to_string(bi + 1) + "/" + std::to_string(numBeams));
        }

        bool anyWeight = false;
        for (size_t ri = 0; ri < numRays && !anyWeight; ++ri) {
            const size_t col = thisBeamStart + rayBixelOff[ri];
            anyWeight = col < weights.size() && weights[col] > 0.0;
        }
        if (!anyWeight) continue;

        BeamData beamData = initBeam(*beam, patientData, doseGrid, voxels);

        std::vector<double> beamWeights(numRays, 0.0);
        for (size_t ray = 0; ray < numRays; ++ray) {
            const size_t column = thisBeamStart + rayBixelOff[ray];
            if (column < weights.size()) {
                const Vec3 pos = beam->getRay(ray)->getRayPosBev();
                // Absolute MU calibration (see buildFluenceModel): applied to the per-ray weights so the
                // direct-deposition kernels stay unit-normalized physics. Left-to-right association keeps
                // the default factor of 1.0 bit-exact.
                beamWeights[ray] = weights[column] * m_beamModel.relativeFluence(std::hypot(pos[0], pos[2])) *
                                   m_beamModel.outputCGyPerMU;
            }
        }
        gpuDose->accumulate(*beam, beamData.voxelIndices, beamData.bevCoords, beamData.radDepths,
            beamData.geoDistances, beamData.kernelInterps, beamWeights, m_betas, m_mu, m_SAD,
            m_lateralCutOff, m_options.divergentBixels, m_beamModel.extraAttenuation,
            m_beamModel.extraAttenuationRefDepth);
    }

    DoseMatrix dose;
    dose.setGrid(doseGrid);
    dose.allocate();
    const auto values = gpuDose->result();
    std::copy(values.begin(), values.end(), dose.data());

    if (m_progressCallback) {
        m_progressCallback(static_cast<int>(numBeams), static_cast<int>(numBeams), "Done");
    }
    Logger::info("PencilBeamEngine: direct dose completed in " + std::to_string(
        std::chrono::duration<double>(std::chrono::steady_clock::now() - directStart).count()) + "s");
    return dose;
#endif
}


// ────────────────────────────────────────────────
// buildPointKernels: lateral kernels for a fluence image (no bixel field), summed over pixel boxes
// ────────────────────────────────────────────────
std::array<std::vector<double>, 3> PencilBeamEngine::buildPointKernels(
    size_t kernelIdx, double pixelMm, size_t& tableSize) const
{
    const double res = m_convResolution;
    const int f = std::max(1, static_cast<int>(std::lround(pixelMm / res)) | 1);  // odd: symmetric pixel box
    const double h = f * res;
    const int mi = static_cast<int>(std::floor(m_lateralCutOff / h));
    const size_t M = static_cast<size_t>(2 * mi + 1);
    tableSize = M;

    const int L = mi * f + f + 2;  // half extent of the radial kernel grid, in fine pixels
    const double sigma = m_penumbraFWHM / std::sqrt(8.0 * std::log(2.0));
    const int gaussLimit = static_cast<int>(std::ceil(5.0 * sigma / res));
    const size_t gaussN = static_cast<size_t>(2 * gaussLimit);
    std::vector<double> gaussFilter(gaussN * gaussN, 0.0);
    const double gaussNorm = 1.0 / (2.0 * M_PI * sigma * sigma / (res * res));
    for (size_t ri = 0; ri < gaussN; ++ri) {
        for (size_t ci = 0; ci < gaussN; ++ci) {
            const double gx = (static_cast<double>(ri) - gaussLimit) * res;
            const double gz = (static_cast<double>(ci) - gaussLimit) * res;
            gaussFilter[ri * gaussN + ci] = gaussNorm * std::exp(-(gx * gx + gz * gz) / (2.0 * sigma * sigma));
        }
    }

    std::array<std::vector<double>, 3> tables;
    const auto& entry = m_kernelEntries.at(kernelIdx);
    const size_t kernelN = static_cast<size_t>(2 * L);
    const size_t padSize = kernelN + gaussN;
    const long c0 = static_cast<long>(gaussLimit) + L;   // grid index of zero offset after the convolution

    for (int k = 0; k < 3; ++k) {
        auto& table = tables[static_cast<size_t>(k)];
        table.assign(M * M, 0.0);
        const auto& kernel1d = (k == 0) ? entry.kernel1 : (k == 1) ? entry.kernel2 : entry.kernel3;
        if (kernel1d.empty() || m_kernelPos.empty()) continue;

        std::vector<double> kernel2d(kernelN * kernelN, 0.0);
        for (size_t ri = 0; ri < kernelN; ++ri) {
            for (size_t ci = 0; ci < kernelN; ++ci) {
                const double x = (static_cast<double>(ri) - L) * res;
                const double z = (static_cast<double>(ci) - L) * res;
                const double r = std::sqrt(x * x + z * z);
                if (r > m_kernelPos.back()) continue;
                size_t lo = 0;
                for (size_t pi = 0; pi + 1 < m_kernelPos.size(); ++pi) {
                    if (m_kernelPos[pi + 1] >= r) { lo = pi; break; }
                }
                double t = 0.0;
                if (lo + 1 < m_kernelPos.size() && m_kernelPos[lo + 1] != m_kernelPos[lo])
                    t = (r - m_kernelPos[lo]) / (m_kernelPos[lo + 1] - m_kernelPos[lo]);
                t = std::clamp(t, 0.0, 1.0);
                kernel2d[ri * kernelN + ci] = (1.0 - t) * kernel1d[lo] + t * kernel1d[std::min(lo + 1, kernel1d.size() - 1)];
            }
        }

        const auto conv = FFT2D::convolve2DPadded(gaussFilter, gaussN, gaussN, kernel2d, kernelN, kernelN, padSize);
        const int half = (f - 1) / 2;
        for (int i = -mi; i <= mi; ++i) {
            for (int j = -mi; j <= mi; ++j) {
                if (std::hypot(i * h, j * h) > m_lateralCutOff) continue;
                double sum = 0.0;
                for (int da = -half; da <= half; ++da)
                    for (int db = -half; db <= half; ++db)
                        sum += conv[static_cast<size_t>(c0 + i * f + da) * padSize + static_cast<size_t>(c0 + j * f + db)];
                table[static_cast<size_t>(i + mi) * M + static_cast<size_t>(j + mi)] = sum;
            }
        }
    }
    return tables;
}

// ────────────────────────────────────────────────
// buildFluenceModel: per-beam voxel geometry for matrix-free dose
// ────────────────────────────────────────────────
FluenceDoseModel PencilBeamEngine::buildFluenceModel(
    const Plan& plan,
    const Stf& stf,
    const PatientData& patientData,
    const Grid& doseGrid,
    const FluenceModelOptions& options)
{
    const auto modelStart = std::chrono::steady_clock::now();
    // CUDA is a hard requirement for dose calculation. The CPU backend builds the host-side model
    // only as the reference implementation for the CPU-vs-CUDA comparison tests, which opt in
    // explicitly; production surfaces reject it (CLI --backend cpu, GUI) and FluenceDoseOperator
    // refuses to compute on a model without its CUDA backend, so it can never run a plan silently.
    if (options.backend == DoseComputeBackend::CPU && !options.allowCpuModelForTests)
        throw std::runtime_error("PencilBeamEngine: the CPU compute backend was removed; OptiRad "
            "requires CUDA for dose calculation (use --backend auto or cuda)");
    // Safety net for the per-beam stream syncs below: the app entry points already configure this
    // in main() (early enough to avoid creating the primary context), and this is a one-shot no-op
    // there. It is what guarantees no entry point - validation tools, tests, a future front-end -
    // can reach the device with the default spinning scheduler.
    configureCudaDeviceScheduling();
    m_options.gpuRayTracing = options.backend != DoseComputeBackend::CPU;
    m_options.requireGpuRayTracing = options.backend != DoseComputeBackend::CPU;
    m_bixelWidth = plan.getStfProperties().bixelWidth;
    initDoseCalc(plan, doseGrid, patientData);
    m_options.divergentBixels = true;

    const double res = m_convResolution;
    const double h = std::max(1, static_cast<int>(std::lround(options.pixelMm / res)) | 1) * res;
    const double boxMm = std::floor(m_bixelWidth / res) * res;  // bixels are modelled as whole 0.5 mm pixel boxes
    // The kernel grid puts a bixel's dose centre (fieldN - 1) / 2 - fieldLimit pixels off its nominal
    // position (inherited from matRad's grid convention); reproduced so the model agrees with the
    // per-ray kernel-interpolator geometry used by the direct dose.
    const int fieldN = static_cast<int>(std::floor(m_bixelWidth / res));
    const int fieldLimit = static_cast<int>(std::ceil(m_bixelWidth / (2.0 * res)));
    const double bixelShiftMm = (0.5 * (fieldN - 1) - fieldLimit) * res;

    double extent = 0.0;
    for (size_t bi = 0; bi < stf.getCount(); ++bi) {
        const auto* beam = stf.getBeam(bi);
        if (!beam) continue;
        for (size_t ri = 0; ri < beam->getNumOfRays(); ++ri) {
            const auto pos = beam->getRay(ri)->getRayPosBev();
            extent = std::max({extent, std::abs(pos[0]), std::abs(pos[2])});
        }
    }
    extent += 0.5 * boxMm;
    const size_t n = FFT2D::nextPow2(static_cast<size_t>(std::ceil(2.0 * (extent + m_lateralCutOff) / h)) + 4);

    FluenceDoseModel model(doseGrid.getNumVoxels(), n, h, boxMm);
    // With coverFullDomain the records cover the external body, exactly the voxels
    // calculateDoseDirect deposits into; the mask still excludes voxels outside the body.
    const std::vector<size_t> voxels =
        collectDoseVoxels(patientData, doseGrid, options.coverFullDomain ? false : m_options.excludeExternal);
    if (voxels.size() < doseGrid.getNumVoxels()) {
        std::vector<uint8_t> mask(doseGrid.getNumVoxels(), 0);
        for (size_t idx : voxels) mask[idx] = 1;
        model.setComputedRows(std::move(mask));
    }
    model.setCoversDoseDomain(options.coverFullDomain);
    model.setExcludesExternal(options.coverFullDomain ? false : m_options.excludeExternal);
    const size_t numBeams = stf.getCount();
    const double half = static_cast<double>(n / 2);

    // Per-beam preparation (BEV geometry, radiological-depth trace, voxel records) is independent per
    // beam and dominates model preparation, so it runs in parallel; the model is then assembled
    // beam-major with the kernel tables in first-seen order, exactly as a serial build would, making
    // the records bitwise identical.
#ifdef _OPENMP
    if (m_options.numThreads > 0) omp_set_num_threads(m_options.numThreads);
#endif
    struct PreparedBeam {
        std::vector<FluenceDoseModel::VoxelRecord> records;
        size_t kernelIdx = 0;
        bool built = false;   // false when cancellation stopped the beam before it was prepared
    };
    std::vector<PreparedBeam> prepared(numBeams);
    std::exception_ptr failure;
    std::mutex failureMutex;
    // Progress: the heavy work is the parallel phase, so report from there. The callback writes
    // plain GUI ints and must not run concurrently, so whichever thread crosses a multiple of 5
    // done beams fires it under a small mutex (cancelled/skipped beams count too, so the count
    // reaches the total).
    std::atomic<int> doneCount{0};
    std::mutex progressMutex;

    #pragma omp parallel for schedule(dynamic, 1)
    for (size_t bi = 0; bi < numBeams; ++bi) {
        const auto* beam = stf.getBeam(bi);
        if (!(m_cancelFlag && m_cancelFlag->load())) {
            try {
                if (beam) {
                    BeamData bd = initBeam(*beam, patientData, doseGrid, voxels, false);
                    prepared[bi].kernelIdx = bd.kernelIdx;
                    auto& records = prepared[bi].records;
                    records.reserve(bd.voxelIndices.size());
                    for (size_t i = 0; i < bd.voxelIndices.size(); ++i) {
                        const Vec3& bev = bd.bevCoords[i];
                        const double depth = m_SAD + bev[1];
                        const double radDepth = bd.radDepths[i];
                        const double geoDist = bd.geoDistances[i];
                        if (depth < 1.0 || radDepth <= 0.0 || geoDist < 1.0) continue;

                        const double fx = (bev[0] * m_SAD / depth - bixelShiftMm) / h + half;
                        const double fz = (bev[2] * m_SAD / depth - bixelShiftMm) / h + half;
                        if (fx < 0.0 || fz < 0.0 || fx >= static_cast<double>(n - 1) || fz >= static_cast<double>(n - 1)) continue;

                        FluenceDoseModel::VoxelRecord rec;
                        rec.voxel = static_cast<uint32_t>(bd.voxelIndices[i]);
                        rec.fx = static_cast<float>(fx);
                        rec.fz = static_cast<float>(fz);
                        const double invSq = (m_SAD * m_SAD) / (geoDist * geoDist);
                        const double depthCorr = m_beamModel.depthDoseCorrection(radDepth);
                        // Absolute MU calibration: the machine output factor is folded into the per-voxel
                        // depth-dose factors, which every consumer of the records multiplies by fluence (CPU
                        // gather, CUDA gather and adjoint), so dose and gradients scale together. Multiplying
                        // by exactly 1.0 is bit-exact, so the default leaves record bytes and hashes unchanged.
                        for (int k = 0; k < 3; ++k) {
                            const double beta = m_betas[static_cast<size_t>(k)];
                            const double denom = beta - m_mu;
                            const double depthDose = std::abs(denom) > 1e-12
                                ? (beta / denom) * (std::exp(-m_mu * radDepth) - std::exp(-beta * radDepth))
                                : m_mu * radDepth * std::exp(-m_mu * radDepth);
                            rec.d[k] = static_cast<float>(depthDose * invSq * depthCorr *
                                                          m_beamModel.outputCGyPerMU);
                        }
                        records.push_back(rec);
                    }
                }
                prepared[bi].built = true;
            } catch (...) {
                std::lock_guard<std::mutex> guard(failureMutex);
                if (!failure) failure = std::current_exception();
            }
        }
        if (m_progressCallback) {
            const int done = doneCount.fetch_add(1, std::memory_order_relaxed) + 1;
            if (done % 5 == 0 || done == static_cast<int>(numBeams)) {
                std::lock_guard<std::mutex> guard(progressMutex);
                m_progressCallback(done, static_cast<int>(numBeams),
                                   "Beams " + std::to_string(done) + "/" + std::to_string(numBeams));
            }
        }
    }
    if (failure) std::rethrow_exception(failure);

    for (size_t bi = 0; bi < numBeams; ++bi) {
        if (!prepared[bi].built) break;   // cancelled: a serial build stopped at this beam
        if (!model.hasKernel(prepared[bi].kernelIdx)) {
            size_t tableSize = 0;
            auto tables = buildPointKernels(prepared[bi].kernelIdx, h, tableSize);
            model.addKernel(prepared[bi].kernelIdx, tables, tableSize);
        }
        model.addBeam(prepared[bi].kernelIdx, std::move(prepared[bi].records));
    }

    model.setPrimaryFluence(m_beamModel.useCustomPrimaryFluence, m_beamModel.primaryFluence);
    if (m_progressCallback)
        m_progressCallback(static_cast<int>(numBeams), static_cast<int>(numBeams), "Done");
    Logger::info("PencilBeamEngine: fluence model " + std::to_string(numBeams) + " beams, image " +
                 std::to_string(n) + "x" + std::to_string(n) + " @ " + std::to_string(h) + " mm, " +
                 std::to_string(model.memoryBytes() / (1024 * 1024)) + " MB");
    // Always required for Auto/CUDA: a model without its CUDA backend cannot compute dose (the CPU
    // compute path is closed off in production), so a budget or device failure throws here with the
    // memory numbers instead of returning a CPU model that would fail later. The CPU backend builds
    // a host-only model as the test reference; it is never accepted by FluenceDoseOperator's default
    // (production) mode.
    if (options.backend != DoseComputeBackend::CPU)
        model.enableCuda(options.gpuMemoryBudgetMiB * size_t(1024 * 1024), options.forwardOnly);
    Logger::info("PencilBeamEngine: model preparation completed in " + std::to_string(
        std::chrono::duration<double>(std::chrono::steady_clock::now() - modelStart).count()) + "s");
    return model;
}

} // namespace optirad
