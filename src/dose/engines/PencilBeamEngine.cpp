#include "PencilBeamEngine.hpp"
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
void PencilBeamEngine::initDoseCalc(const Plan& plan, const Grid& doseGrid) {
    const auto& machine = plan.getMachine();
    const auto& data = machine.getData();
    const auto& meta = machine.getMeta();

    m_betas = data.betas;
    m_mu = data.m;
    m_SAD = meta.SAD;
    m_SCD = meta.SCD;
    m_penumbraFWHM = data.penumbraFWHMatIso;
    m_kernelPos = data.kernelPos;
    m_kernelEntries = data.kernel;
    m_beamModel = MachineData{};
    m_beamModel.useCustomPrimaryFluence = data.useCustomPrimaryFluence;
    m_beamModel.primaryFluence = data.primaryFluence;
    m_beamModel.extraAttenuation = data.extraAttenuation;
    m_beamModel.extraAttenuationRefDepth = data.extraAttenuationRefDepth;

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
        // The CPU Siddon trace below only serves the legacy stored-Dij path (gpuRayTracing == false),
        // which is removed with the Dij engine; the matrix-free and direct paths always trace on GPU.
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
// initRay: select voxels within lateral cutoff and compute iso-plane positions
// ────────────────────────────────────────────────
PencilBeamEngine::RayVoxelData PencilBeamEngine::initRay(
    const Ray& ray, const Beam& beam, const BeamData& beamData)
{
    RayVoxelData rd;

    // Ray target in BEV
    Vec3 rayPosBev = ray.getRayPosBev();
    rd.fluenceScale = m_beamModel.relativeFluence(std::hypot(rayPosBev[0], rayPosBev[2]));

    // For each voxel, check if within lateral cutoff from this ray
    for (size_t i = 0; i < beamData.bevCoords.size(); ++i) {
        const Vec3& bev = beamData.bevCoords[i];
        double geoDist = beamData.geoDistances[i];

        if (geoDist < 1e-6) continue;

        // BEV: x is lateral, y is depth (along beam), z is lateral
        // Depth in BEV is along y axis: depth = SAD + bev[1] (since source is at -SAD)
        double depth = m_SAD + bev[1];
        if (depth < 1.0) continue; // Behind source

        // Restore the previous lateral projection math used before the regression.
        // This projects the voxel offset to the isocenter plane before subtracting the ray position,
        // matching the historical beamlet geometry and avoiding an incorrect field expansion.
        double isoLatX, isoLatZ;
        if (m_options.divergentBixels) {
            isoLatX = bev[0] * m_SAD / depth - rayPosBev[0];
            isoLatZ = bev[2] * m_SAD / depth - rayPosBev[2];
        } else {
            isoLatX = (bev[0] - rayPosBev[0]) * m_SAD / depth;
            isoLatZ = (bev[2] - rayPosBev[2]) * m_SAD / depth;
        }

        double radialDist = std::sqrt(isoLatX * isoLatX + isoLatZ * isoLatZ);

        if (radialDist <= m_lateralCutOff) {
            rd.localIndices.push_back(i);
            rd.isoLatX.push_back(isoLatX);
            rd.isoLatZ.push_back(isoLatZ);
        }
    }

    return rd;
}

// ────────────────────────────────────────────────
// calcBixelDose: Bortfeld formula for a single bixel
// ────────────────────────────────────────────────
std::vector<double> PencilBeamEngine::calcBixelDose(
    const RayVoxelData& rayData,
    const BeamData& beamData,
    double SAD)
{
    size_t n = rayData.localIndices.size();
    std::vector<double> dose(n, 0.0);

    for (size_t vi = 0; vi < n; ++vi) {
        size_t idx = rayData.localIndices[vi];
        double radDepth = beamData.radDepths[idx];
        double geoDist = beamData.geoDistances[idx];
        double isoX = rayData.isoLatX[vi];
        double isoZ = rayData.isoLatZ[vi];

        if (radDepth <= 0.0 || geoDist < 1.0) continue;

        // Bortfeld depth-dose formula for 3 components
        double totalDose = 0.0;
        for (int k = 0; k < 3; ++k) {
            double beta = m_betas[k];
            double denom = beta - m_mu;

            double depthDose = 0.0;
            if (std::abs(denom) > 1e-12) {
                depthDose = (beta / denom) *
                    (std::exp(-m_mu * radDepth) - std::exp(-beta * radDepth));
            } else {
                // Special case: beta ≈ mu → use L'Hôpital limit = mu * d * exp(-mu*d)
                depthDose = m_mu * radDepth * std::exp(-m_mu * radDepth);
            }

            // Lateral kernel profile (from convolved interpolator)
            double lateralVal = beamData.kernelInterps[k](isoX, isoZ);

            totalDose += depthDose * lateralVal;
        }

        // Inverse square correction
        double invSq = (SAD * SAD) / (geoDist * geoDist);
        totalDose *= invSq * rayData.fluenceScale * m_beamModel.depthDoseCorrection(radDepth);

        // Clamp negative (can arise from FFT ringing)
        if (totalDose < 0.0) totalDose = 0.0;

        dose[vi] = totalDose;
    }

    return dose;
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
        // reference must have a Dij row; resampleMaskNearestToGrid alone misses boundary voxels.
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
// calculateDij: main dij computation loop
// ────────────────────────────────────────────────
DoseInfluenceMatrix PencilBeamEngine::calculateDij(
    const Plan& plan,
    const Stf& stf,
    const PatientData& patientData,
    const Grid& doseGrid)
{
    auto startTime = std::chrono::steady_clock::now();

    m_bixelWidth = plan.getStfProperties().bixelWidth;
    initDoseCalc(plan, doseGrid);

    // Apply OMP thread setting from options
    const auto& opts = m_options;
#ifdef _OPENMP
    if (opts.numThreads > 0) {
        omp_set_num_threads(opts.numThreads);
    }
    Logger::info("PencilBeamEngine: Using " +
        std::to_string(opts.numThreads > 0 ? opts.numThreads : omp_get_max_threads()) +
        " OpenMP threads");
#endif
    Logger::info("PencilBeamEngine: absoluteThreshold=" +
        std::to_string(opts.absoluteThreshold) +
        ", relativeThreshold=" + std::to_string(opts.relativeThreshold));

    // Ensure ED volume exists
    if (!patientData.getEDVolume()) {
        Logger::warn("PencilBeamEngine: No electron density volume. Using unit density.");
    }

    std::vector<size_t> doseVoxelIndices = collectDoseVoxels(patientData, doseGrid, opts.excludeExternal);

    // Count total bixels across all beams
    size_t totalBixels = stf.getTotalNumOfBixels();
    size_t numDoseVoxels = doseGrid.getNumVoxels();

    Logger::info("PencilBeamEngine: Dij dimensions = " +
        std::to_string(numDoseVoxels) + " voxels x " +
        std::to_string(totalBixels) + " bixels");
    Logger::info("PencilBeamEngine: Active voxels (in structures) = " +
        std::to_string(doseVoxelIndices.size()));

    // Allocate Dij
    DoseInfluenceMatrix dij(numDoseVoxels, totalBixels);
    if (doseVoxelIndices.size() < numDoseVoxels) {
        std::vector<uint8_t> mask(numDoseVoxels, 0);
        for (size_t idx : doseVoxelIndices) mask[idx] = 1;
        dij.setComputedRows(std::move(mask));
    }

    // Precompute bixel offsets for each beam and ray
    // bixelOffsets[bi] = global bixel index where beam bi starts
    size_t numBeams = stf.getCount();
    std::vector<size_t> beamBixelOffset(numBeams + 1, 0);
    for (size_t bi = 0; bi < numBeams; ++bi) {
        const auto* beam = stf.getBeam(bi);
        size_t beamBixels = 0;
        if (beam) {
            for (size_t ri = 0; ri < beam->getNumOfRays(); ++ri) {
                const auto* ray = beam->getRay(ri);
                if (ray) beamBixels += ray->getNumOfBixels();
            }
        }
        beamBixelOffset[bi + 1] = beamBixelOffset[bi] + beamBixels;
    }

    // Stats
    size_t totalEntriesBefore = 0;
    size_t totalEntriesAfter = 0;

    // Main loop: beams → parallel rays → bixels
    for (size_t bi = 0; bi < numBeams; ++bi) {
        if (m_cancelFlag && m_cancelFlag->load()) {
            Logger::warn("PencilBeamEngine: Cancelled by user.");
            break;
        }

        const auto* beam = stf.getBeam(bi);
        if (!beam) continue;

        size_t numRays = beam->getNumOfRays();

        Logger::info("PencilBeamEngine: Processing beam " + std::to_string(bi + 1) +
            "/" + std::to_string(numBeams) +
            " (gantry=" + std::to_string(beam->getGantryAngle()) +
            " deg, couch=" + std::to_string(beam->getCouchAngle()) +
            " deg, " + std::to_string(numRays) + " rays)");

        if (m_progressCallback) {
            m_progressCallback(static_cast<int>(bi), static_cast<int>(numBeams),
                "Beam " + std::to_string(bi + 1) + "/" + std::to_string(numBeams));
        }

        // Per-beam initialization (parallelised radDepth + BEV)
        BeamData beamData = initBeam(*beam, patientData, doseGrid, doseVoxelIndices);

        // Precompute per-ray bixel offset within this beam
        std::vector<size_t> rayBixelOff(numRays + 1, 0);
        for (size_t ri = 0; ri < numRays; ++ri) {
            const auto* ray = beam->getRay(ri);
            rayBixelOff[ri + 1] = rayBixelOff[ri] + (ray ? ray->getNumOfBixels() : 0);
        }

        size_t beamStart = beamBixelOffset[bi];
        size_t beamEntriesBefore = 0;
        size_t beamEntriesAfter = 0;

        // ── Parallel ray processing ──
        // Each thread collects COO entries locally, then merges under critical section.
        #pragma omp parallel reduction(+:beamEntriesBefore,beamEntriesAfter)
        {
            // Thread-local COO buffers
            std::vector<uint32_t> localRows;
            std::vector<uint32_t> localCols;
            std::vector<float>    localVals;

            #pragma omp for schedule(dynamic, 4)
            for (size_t ri = 0; ri < numRays; ++ri) {
                const auto* ray = beam->getRay(ri);
                if (!ray) continue;

                // Per-ray initialization (voxel selection within lateral cutoff)
                RayVoxelData rayData = initRay(*ray, *beam, beamData);

                if (rayData.localIndices.empty()) continue;

                // Per-bixel dose calculation (photons: 1 bixel per ray)
                auto bixelDose = calcBixelDose(rayData, beamData, m_SAD);

                size_t bixelCol = beamStart + rayBixelOff[ri];

                // Find max dose for this bixel (for relative threshold)
                double maxDose = 0.0;
                for (size_t vi = 0; vi < bixelDose.size(); ++vi) {
                    if (bixelDose[vi] > maxDose) maxDose = bixelDose[vi];
                }

                double relThresh = maxDose * opts.relativeThreshold;
                double threshold = std::max(relThresh, opts.absoluteThreshold);

                beamEntriesBefore += bixelDose.size();

                // Filter and collect entries
                for (size_t vi = 0; vi < rayData.localIndices.size(); ++vi) {
                    if (bixelDose[vi] >= threshold) {
                        size_t voxelIdx = beamData.voxelIndices[rayData.localIndices[vi]];
                        localRows.push_back(static_cast<uint32_t>(voxelIdx));
                        localCols.push_back(static_cast<uint32_t>(bixelCol));
                        localVals.push_back(static_cast<float>(bixelDose[vi]));
                        beamEntriesAfter++;
                    }
                }
            }

            // Merge thread-local COO into shared Dij
            #pragma omp critical
            {
                dij.appendBatch(localRows, localCols, localVals);
            }
        } // end parallel

        // One CSR block per beam: only this beam's COO entries are ever held in memory.
        dij.endBlock();

        totalEntriesBefore += beamEntriesBefore;
        totalEntriesAfter += beamEntriesAfter;
        
        double pctKept = beamEntriesBefore > 0
            ? 100.0 * static_cast<double>(beamEntriesAfter) / static_cast<double>(beamEntriesBefore)
            : 0.0;
        Logger::info("PencilBeamEngine: Beam " + std::to_string(bi + 1) +
            ": " + std::to_string(beamEntriesAfter) + " entries kept" +
            " (threshold removed " + std::to_string(100.0 - pctKept).substr(0, 5) + "%" +
            ", Dij size ~" + std::to_string(dij.getNumNonZeros() * 8 / (1024 * 1024)) + " MB total)");
    }

    // Finalize: convert to CSR sparse format
    Logger::info("PencilBeamEngine: Finalizing Dij (sparse conversion)...");
    Logger::info("PencilBeamEngine: Total entries before threshold: " +
        std::to_string(totalEntriesBefore) +
        ", after: " + std::to_string(totalEntriesAfter) +
        " (" + std::to_string(totalEntriesBefore > 0
            ? 100.0 * static_cast<double>(totalEntriesAfter) / static_cast<double>(totalEntriesBefore)
            : 0.0).substr(0, 5) + "% kept)");
    dij.finalize();

    auto endTime = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(endTime - startTime).count();
    Logger::info("PencilBeamEngine: Dij computation complete in " +
        std::to_string(elapsed) + "s" +
        " (nnz=" + std::to_string(dij.getNumNonZeros()) + ")");

    if (m_progressCallback) {
        m_progressCallback(static_cast<int>(numBeams), static_cast<int>(numBeams), "Done");
    }

    return dij;
}

// ────────────────────────────────────────────────
// calculateDose: forward dose from Dij and weights
// ────────────────────────────────────────────────
DoseMatrix PencilBeamEngine::calculateDose(
    const DoseInfluenceMatrix& dij,
    const std::vector<double>& weights,
    const Grid& grid)
{
    DoseMatrix dose;
    dose.setGrid(grid);
    dose.allocate();

    auto doseVec = dij.computeDose(weights);

    // Copy into dose matrix
    auto dims = grid.getDimensions();
    size_t nx = dims[0], ny = dims[1], nz = dims[2];

    for (size_t k = 0; k < nz; ++k) {
        for (size_t j = 0; j < ny; ++j) {
            for (size_t i = 0; i < nx; ++i) {
                size_t flatIdx = i + j * nx + k * nx * ny;
                if (flatIdx < doseVec.size()) {
                    dose.at(i, j, k) = doseVec[flatIdx];
                }
            }
        }
    }

    return dose;
}

// ────────────────────────────────────────────────
// calculateDoseDirect: dose of a weight vector without storing a Dij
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
    m_bixelWidth = plan.getStfProperties().bixelWidth;
    // Direct dose is CUDA-only: radiological depths must be traced on the device too, regardless
    // of the options the caller happened to configure (the CPU ray-deposition loop was removed).
    // Restore the caller's flags afterwards so a reused engine keeps its configured Dij behaviour.
    const bool savedGpuRayTracing = m_options.gpuRayTracing;
    const bool savedRequireGpuRayTracing = m_options.requireGpuRayTracing;
    m_options.gpuRayTracing = true;
    m_options.requireGpuRayTracing = true;
    const auto optionGuard = std::shared_ptr<void>(nullptr, [this, savedGpuRayTracing,
        savedRequireGpuRayTracing](void*) {
        m_options.gpuRayTracing = savedGpuRayTracing;
        m_options.requireGpuRayTracing = savedRequireGpuRayTracing;
    });
    initDoseCalc(plan, doseGrid);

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
                beamWeights[ray] = weights[column] * m_beamModel.relativeFluence(std::hypot(pos[0], pos[2]));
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
// calculateBeamDij: one Dij column per beam, bixels pre-weighted
// ────────────────────────────────────────────────
DoseInfluenceMatrix PencilBeamEngine::calculateBeamDij(
    const Plan& plan,
    const Stf& stf,
    const PatientData& patientData,
    const Grid& doseGrid,
    const std::vector<double>& weights)
{
    m_bixelWidth = plan.getStfProperties().bixelWidth;
    initDoseCalc(plan, doseGrid);

    int numThreads = 1;
#ifdef _OPENMP
    if (m_options.numThreads > 0) omp_set_num_threads(m_options.numThreads);
    numThreads = omp_get_max_threads();
#endif

    const std::vector<size_t> voxels = collectDoseVoxels(patientData, doseGrid, m_options.excludeExternal);
    const size_t numVoxels = doseGrid.getNumVoxels();
    const size_t numBeams = stf.getCount();

    DoseInfluenceMatrix dij(numVoxels, numBeams);
    if (voxels.size() < numVoxels) {
        std::vector<uint8_t> mask(numVoxels, 0);
        for (size_t idx : voxels) mask[idx] = 1;
        dij.setComputedRows(std::move(mask));
    }

    std::vector<std::vector<double>> acc(static_cast<size_t>(numThreads));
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
        if (!anyWeight) continue;  // empty column

        BeamData beamData = initBeam(*beam, patientData, doseGrid, voxels);

        #pragma omp parallel
        {
            int tid = 0;
#ifdef _OPENMP
            tid = omp_get_thread_num();
#endif
            auto& local = acc[static_cast<size_t>(tid)];
            if (local.empty()) local.assign(numVoxels, 0.0);

            #pragma omp for schedule(dynamic, 4)
            for (size_t ri = 0; ri < numRays; ++ri) {
                const auto* ray = beam->getRay(ri);
                if (!ray) continue;
                const size_t col = thisBeamStart + rayBixelOff[ri];
                const double w = col < weights.size() ? weights[col] : 0.0;
                if (w <= 0.0) continue;

                RayVoxelData rayData = initRay(*ray, *beam, beamData);
                if (rayData.localIndices.empty()) continue;
                const auto bixelDose = calcBixelDose(rayData, beamData, m_SAD);
                for (size_t vi = 0; vi < bixelDose.size(); ++vi)
                    local[beamData.voxelIndices[rayData.localIndices[vi]]] += w * bixelDose[vi];
            }
        }

        // Reduce the thread accumulators over the active voxels, threshold, and close one block.
        std::vector<double> beamDose(voxels.size(), 0.0);
        double maxDose = 0.0;
        for (size_t k = 0; k < voxels.size(); ++k) {
            double sum = 0.0;
            for (auto& local : acc) {
                if (local.empty()) continue;
                sum += local[voxels[k]];
                local[voxels[k]] = 0.0;
            }
            beamDose[k] = sum;
            maxDose = std::max(maxDose, sum);
        }
        const double threshold = std::max(maxDose * m_options.relativeThreshold, m_options.absoluteThreshold);

        std::vector<uint32_t> rows, cols;
        std::vector<float> vals;
        for (size_t k = 0; k < voxels.size(); ++k) {
            if (beamDose[k] > 0.0 && beamDose[k] >= threshold) {
                rows.push_back(static_cast<uint32_t>(voxels[k]));
                cols.push_back(static_cast<uint32_t>(bi));
                vals.push_back(static_cast<float>(beamDose[k]));
            }
        }
        dij.appendBatch(rows, cols, vals);
        dij.endBlock();
    }

    dij.finalize();
    if (m_progressCallback) {
        m_progressCallback(static_cast<int>(numBeams), static_cast<int>(numBeams), "Done");
    }
    return dij;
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
    // explicitly; production surfaces reject it (CLI --backend cpu, GUI, FinalDose maps the legacy
    // Dij path to Auto) and FluenceDoseOperator refuses to compute on a model without its CUDA
    // backend, so it can never run a plan silently.
    if (options.backend == DoseComputeBackend::CPU && !options.allowCpuModelForTests)
        throw std::runtime_error("PencilBeamEngine: the CPU compute backend was removed; OptiRad "
            "requires CUDA for dose calculation (use --backend auto or cuda)");
    m_options.gpuRayTracing = options.backend != DoseComputeBackend::CPU;
    m_options.requireGpuRayTracing = options.backend != DoseComputeBackend::CPU;
    m_bixelWidth = plan.getStfProperties().bixelWidth;
    initDoseCalc(plan, doseGrid);
    m_options.divergentBixels = true;

    const double res = m_convResolution;
    const double h = std::max(1, static_cast<int>(std::lround(options.pixelMm / res)) | 1) * res;
    const double boxMm = std::floor(m_bixelWidth / res) * res;  // the Dij engine models bixels as whole 0.5 mm pixels
    // The Dij engine's kernel grid puts a bixel's dose centre (fieldN - 1) / 2 - fieldLimit pixels off its nominal
    // position (inherited from matRad's grid convention); reproduced so both engines agree.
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
                        for (int k = 0; k < 3; ++k) {
                            const double beta = m_betas[static_cast<size_t>(k)];
                            const double denom = beta - m_mu;
                            const double depthDose = std::abs(denom) > 1e-12
                                ? (beta / denom) * (std::exp(-m_mu * radDepth) - std::exp(-beta * radDepth))
                                : m_mu * radDepth * std::exp(-m_mu * radDepth);
                            rec.d[k] = static_cast<float>(depthDose * invSq * depthCorr);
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
        model.enableCuda(options.gpuMemoryBudgetMiB * size_t(1024 * 1024));
    Logger::info("PencilBeamEngine: model preparation completed in " + std::to_string(
        std::chrono::duration<double>(std::chrono::steady_clock::now() - modelStart).count()) + "s");
    return model;
}

} // namespace optirad
