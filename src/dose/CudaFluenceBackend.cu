#include "CudaFluenceBackend.hpp"
#include "FluenceDoseModel.hpp"
#include "core/Stf.hpp"
#include "IDoseOperator.hpp"
#include <thrust/device_ptr.h>
#include <thrust/sort.h>

#include <cuda_runtime.h>
#include <cufft.h>
#include "utils/Logger.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <exception>
#include <fstream>
#include <limits>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace optirad {
namespace {

void checkCuda(cudaError_t status) {
    if (status != cudaSuccess) throw std::runtime_error(std::string("CUDA: ") + cudaGetErrorString(status));
}

void checkFft(cufftResult status) {
    if (status != CUFFT_SUCCESS) throw std::runtime_error("cuFFT error " + std::to_string(status));
}

template<class Value> struct DeviceBuffer {
    Value* data = nullptr;
    DeviceBuffer() = default;
    DeviceBuffer(const DeviceBuffer&) = delete;
    DeviceBuffer& operator=(const DeviceBuffer&) = delete;
    DeviceBuffer(DeviceBuffer&& other) noexcept : data(other.data) { other.data = nullptr; }
    DeviceBuffer& operator=(DeviceBuffer&& other) noexcept {
        if (this != &other) { if (data) cudaFree(data); data = other.data; other.data = nullptr; }
        return *this;
    }
    ~DeviceBuffer() { if (data) cudaFree(data); }
    void allocate(size_t count) {
        if (count) checkCuda(cudaMalloc(reinterpret_cast<void**>(&data), count * sizeof(Value)));
    }
};

struct FftPlan {
    cufftHandle handle = 0;
    ~FftPlan() { if (handle) cufftDestroy(handle); }
};

struct BixelBox { double left, right, bottom, top; };
struct PixelLink { size_t bixel; double overlapX, overlapZ; };

__global__ void rasterizeBixels(const size_t* offsets, const PixelLink* links, const double* weights,
                               size_t pixels, float* image) {
    const size_t pixel = blockIdx.x * blockDim.x + threadIdx.x;
    if (pixel >= pixels) return;
    float value = 0.0f;
    for (size_t index = offsets[pixel]; index < offsets[pixel + 1]; ++index) {
        const auto link = links[index];
        value += static_cast<float>(weights[link.bixel] * link.overlapX * link.overlapZ);
    }
    image[pixel] = value;
}

__global__ void gatherBixels(const BixelBox* boxes, size_t count, size_t width, double pixelMm,
                            const float* image, double* gradient) {
    const size_t bixel = blockIdx.x * blockDim.x + threadIdx.x;
    if (bixel >= count) return;
    const auto box = boxes[bixel];
    const int half = static_cast<int>(width / 2);
    const int columnStart = max(0, static_cast<int>(floor(box.left / pixelMm + half - 0.5)));
    const int columnStop = min(static_cast<int>(width) - 1, static_cast<int>(ceil(box.right / pixelMm + half + 0.5)));
    const int rowStart = max(0, static_cast<int>(floor(box.bottom / pixelMm + half - 0.5)));
    const int rowStop = min(static_cast<int>(width) - 1, static_cast<int>(ceil(box.top / pixelMm + half + 0.5)));
    double value = 0.0;
    for (int row = rowStart; row <= rowStop; ++row) {
        const double centerZ = (row - half) * pixelMm;
        const double overlapZ = fmax(0.0, fmin(box.top, centerZ + pixelMm * 0.5) - fmax(box.bottom, centerZ - pixelMm * 0.5)) / pixelMm;
        for (int column = columnStart; column <= columnStop; ++column) {
            const double centerX = (column - half) * pixelMm;
            const double overlapX = fmax(0.0, fmin(box.right, centerX + pixelMm * 0.5) - fmax(box.left, centerX - pixelMm * 0.5)) / pixelMm;
            value += overlapX * overlapZ * image[row * width + column];
        }
    }
    gradient[bixel] = value;
}

__global__ void loadImage(const float* image, cufftDoubleComplex* spectrum, size_t pixels) {
    const size_t index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index < pixels) spectrum[index] = {static_cast<double>(image[index]), 0.0};
}

__global__ void multiplySpectrum(const cufftDoubleComplex* input, const cufftDoubleComplex* kernel,
                                cufftDoubleComplex* output, size_t pixels, bool adjoint, bool accumulate) {
    const size_t index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= pixels) return;
    const auto value = input[index];
    auto factor = kernel[index];
    if (adjoint) factor.y = -factor.y;
    const cufftDoubleComplex product{value.x * factor.x - value.y * factor.y,
                                     value.x * factor.y + value.y * factor.x};
    if (accumulate) {
        output[index].x += product.x;
        output[index].y += product.y;
    } else output[index] = product;
}

__global__ void storeImage(const cufftDoubleComplex* spectrum, float* image, size_t pixels) {
    const size_t index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index < pixels) image[index] = static_cast<float>(spectrum[index].x / static_cast<double>(pixels));
}

__device__ float sample(const float* image, size_t width, float lateral, float longitudinal) {
    const size_t column = static_cast<size_t>(lateral), row = static_cast<size_t>(longitudinal);
    const float horizontal = lateral - static_cast<float>(column);
    const float vertical = longitudinal - static_cast<float>(row);
    const float* pixel = image + row * width + column;
    return (1.0f - vertical) * ((1.0f - horizontal) * pixel[0] + horizontal * pixel[1]) +
           vertical * ((1.0f - horizontal) * pixel[width] + horizontal * pixel[width + 1]);
}

// Deterministic CSR gather: records are stored in voxel order (stable: ties keep the original
// order, see the constructor), so each voxel's records form one contiguous group. The first
// thread of each group sums the group in stored order and writes the voxel once; the other threads
// of the group exit immediately. No atomics, so the result is bitwise reproducible run to run, and
// the work stays proportional to the record count rather than the voxel count. The former version
// atomicAdd'd every record into a shared dose array, which has no ordering guarantee.
__global__ void gatherDose(const FluenceDoseModel::VoxelRecord* records, size_t count,
                          const float* images, size_t width, double* dose) {
    size_t index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index >= count) return;
    if (index > 0 && records[index - 1].voxel == records[index].voxel) return;
    const size_t pixels = width * width;
    const size_t voxel = records[index].voxel;
    double value = dose[voxel];
    do {
        const auto record = records[index];
        value += record.d[0] * sample(images, width, record.fx, record.fz) +
            record.d[1] * sample(images + pixels, width, record.fx, record.fz) +
            record.d[2] * sample(images + 2 * pixels, width, record.fx, record.fz);
        ++index;
    } while (index < count && records[index].voxel == voxel);
    dose[voxel] = value;
}

// Deterministic CSR scatter (adjoint of the bilinear sampling): each record is expanded into its
// four bilinear corner contributions and grouped by fluence pixel at first adjoint use. One warp
// reduces one pixel: lanes take the row's entries in a fixed strided order and a fixed 5-step
// shuffle butterfly folds the partials, so each pixel is written once (in all three component
// planes) with a bitwise reproducible value. The former version atomicAdd'd four contributions per
// record into shared pixels, which is not reproducible run to run. An entry is 4 * record + corner.
__global__ void scatterGradient(const uint32_t* rowOffsets, const uint32_t* rowIndices,
                               const FluenceDoseModel::VoxelRecord* records,
                               size_t pixels, const double* gradient, cufftDoubleComplex* images) {
    const size_t pixel = (static_cast<size_t>(blockIdx.x) * blockDim.x + threadIdx.x) / 32;
    if (pixel >= pixels) return;
    const int lane = static_cast<int>(threadIdx.x & 31);
    const uint32_t begin = rowOffsets[pixel], end = rowOffsets[pixel + 1];
    if (begin == end) {   // most pixels are empty on wide arc models; skip the butterfly
        if (lane == 0) {
            images[pixel] = {0.0, 0.0};
            images[pixels + pixel] = {0.0, 0.0};
            images[2 * pixels + pixel] = {0.0, 0.0};
        }
        return;
    }
    double first = 0.0, second = 0.0, third = 0.0;
    for (uint32_t index = begin + lane; index < end; index += 32) {
        const uint32_t entry = rowIndices[index];
        const auto record = records[entry / 4u];
        const int corner = static_cast<int>(entry % 4u);
        const size_t column = static_cast<size_t>(record.fx), rowBase = static_cast<size_t>(record.fz);
        const double horizontal = record.fx - static_cast<float>(column);
        const double vertical = record.fz - static_cast<float>(rowBase);
        const double weightX = corner & 1 ? horizontal : 1.0 - horizontal;
        const double weightZ = corner >= 2 ? vertical : 1.0 - vertical;
        const double value = gradient[record.voxel];
        first += ((value * record.d[0]) * weightZ) * weightX;
        second += ((value * record.d[1]) * weightZ) * weightX;
        third += ((value * record.d[2]) * weightZ) * weightX;
    }
    for (int offset = 16; offset > 0; offset >>= 1) {
        first += __shfl_down_sync(0xffffffffu, first, offset);
        second += __shfl_down_sync(0xffffffffu, second, offset);
        third += __shfl_down_sync(0xffffffffu, third, offset);
    }
    if (lane == 0) {
        images[pixel] = {first, 0.0};
        images[pixels + pixel] = {second, 0.0};
        images[2 * pixels + pixel] = {third, 0.0};
    }
}

// Group source indices by key with a counting sort: offsets[rowCount + 1] plus a permutation of
// 0..keys.size()-1 ordered by (key, source index). Stable by construction, so the summation order
// inside a row is the original record order and the summed result is reproducible.
void buildCsr(const std::vector<uint32_t>& keys, size_t rowCount,
              std::vector<uint32_t>& offsets, std::vector<uint32_t>& indices) {
    if (keys.size() > std::numeric_limits<uint32_t>::max() - 1)
        throw std::runtime_error("CUDA: too many records for a 32-bit CSR");
    offsets.assign(rowCount + 1, 0u);
    for (const uint32_t key : keys) {
        if (key >= rowCount) throw std::invalid_argument("CUDA: CSR key outside the row count");
        ++offsets[key + 1];
    }
    for (size_t row = 0; row < rowCount; ++row) offsets[row + 1] += offsets[row];
    indices.resize(keys.size());
    std::vector<uint32_t> cursor(offsets.begin(), offsets.begin() + rowCount);
    for (uint32_t source = 0; source < static_cast<uint32_t>(keys.size()); ++source)
        indices[cursor[keys[source]]++] = source;
}

// Stable counting sort of records by voxel id: ties keep the build order, so the gather kernel's
// per-voxel summation order is fixed. Returns the permuted records (one host scratch copy).
std::vector<FluenceDoseModel::VoxelRecord> permuteByVoxel(
    const std::vector<FluenceDoseModel::VoxelRecord>& source) {
    std::vector<FluenceDoseModel::VoxelRecord> result;
    if (source.empty()) return result;
    if (source.size() > std::numeric_limits<uint32_t>::max() - 1)
        throw std::runtime_error("CUDA: too many records for a 32-bit gather CSR");
    uint32_t maxVoxel = 0;
    for (const auto& record : source) maxVoxel = std::max(maxVoxel, record.voxel);
    std::vector<uint32_t> counts(maxVoxel + 2, 0u);
    for (const auto& record : source) ++counts[record.voxel + 1];
    for (size_t row = 0; row < counts.size() - 1; ++row) counts[row + 1] += counts[row];
    std::vector<uint32_t> cursor(counts.begin(), counts.end() - 1);
    result.resize(source.size());
    for (uint32_t index = 0; index < static_cast<uint32_t>(source.size()); ++index)
        result[cursor[source[index].voxel]++] = source[index];
    return result;
}

unsigned blocks(size_t count) { return static_cast<unsigned>((count + 255) / 256); }

struct DoseRank { double dose; size_t voxel; };
struct DoseRankLess {
    __host__ __device__ bool operator()(const DoseRank& first, const DoseRank& second) const {
        return first.dose < second.dose || (first.dose == second.dose && first.voxel < second.voxel);
    }
};

__global__ void rankDoses(const size_t* indices, size_t count, const double* dose, DoseRank* ranked) {
    const size_t index = blockIdx.x * blockDim.x + threadIdx.x;
    if (index < count) ranked[index] = {dose[indices[index]], indices[index]};
}

// Objective cost and voxel-gradient derivative. The value is reduced with per-block partials into
// a scratch array and summed by a single fixed-order block (reduceValue) instead of atomicAdd, so
// the objective fed to the optimizer is bitwise reproducible. The gradient atomicAdds are already
// deterministic: the objective's voxel indices are uniqueness-checked at layout setup, so distinct
// threads touch distinct slots, and the launches run sequentially on one stream.
__global__ void doseObjective(const size_t* indices, const DoseRank* ranked, size_t count, size_t begin,
                             size_t end, int type, double threshold, const double* thresholds, double scale,
                             const double* dose, double* gradient, double* blockPartials) {
    const size_t index = blockIdx.x * blockDim.x + threadIdx.x;
    double partial = 0.0;
    if (index < count && index >= begin && index < end) {
        const size_t voxel = type >= 3 ? ranked[index].voxel : indices[index];
        const double difference = dose[voxel] - (thresholds && type < 3 ? thresholds[index] : threshold);
        bool active = true;
        if (difference == 0.0) active = false;
        else if (type == 1 || type == 4) active = difference > 0.0;
        else if (type == 2 || type == 3) active = difference < 0.0;
        if (active) {
            partial = scale * difference * difference;
            atomicAdd(gradient + voxel, 2.0 * scale * difference);
        }
    }
    __shared__ double shared[256];
    shared[threadIdx.x] = partial;
    __syncthreads();
    for (int stride = 128; stride > 0; stride >>= 1) {
        if (threadIdx.x < stride) shared[threadIdx.x] += shared[threadIdx.x + stride];
        __syncthreads();
    }
    if (threadIdx.x == 0) blockPartials[blockIdx.x] = shared[0];
}

// Fixed-order sum of the block partials into the objective value; runs in one block and
// accumulates, since the launches are sequential on one stream.
__global__ void reduceValue(const double* blockPartials, size_t count, double* value) {
    __shared__ double shared[256];
    double partial = 0.0;
    for (size_t index = threadIdx.x; index < count; index += blockDim.x) partial += blockPartials[index];
    shared[threadIdx.x] = partial;
    __syncthreads();
    for (int stride = 128; stride > 0; stride >>= 1) {
        if (threadIdx.x < stride) shared[threadIdx.x] += shared[threadIdx.x + stride];
        __syncthreads();
    }
    if (threadIdx.x == 0) *value += shared[0];
}

} // namespace

struct CudaFluenceBackend::Impl {
    size_t width = 0, pixels = 0, voxels = 0, bytes = 0;
    int device = 0;
    bool resident = false;
    // Forward-only mode (delivered-dose path): no adjoint CSR, no streamed-mode host copy beyond
    // the one shared with the model; gradient entry points throw. See FluenceModelOptions::forwardOnly.
    bool forwardOnly = false;
    size_t budget = 0;
    FftPlan plan;
    DeviceBuffer<unsigned char> fftWorkspace;
    DeviceBuffer<cufftDoubleComplex> kernels, input, work, scatter;
    DeviceBuffer<float> images;
    DeviceBuffer<double> dose;
    DeviceBuffer<FluenceDoseModel::VoxelRecord> geometry;
    // Records are stored in voxel order (stable: ties keep the original order), which makes the
    // gather deterministic; see the constructor. The adjoint CSR is built eagerly there too, so
    // allocation failures surface at construction where the model can fall back to CPU.
    struct BeamInfo {
        size_t slot = 0, offset = 0, count = 0;
        // Streamed mode: per-call upload source. Shared ownership lets forward-only mode share the
        // voxel-ordered records with the model instead of keeping a second copy alive.
        std::shared_ptr<const std::vector<FluenceDoseModel::VoxelRecord>> hostRecords;
        DeviceBuffer<uint32_t> scatterOffsets, scatterIndices;
    };
    std::vector<BeamInfo> beams;
    std::mutex mutex;
    // CSR build cost accounting for the one-time log line. scatterCsrs/scatterCsrMs are summed
    // across the parallel build region (see the constructor), so they need atomicity; scatterCsrMs
    // is the aggregate time spent inside buildScatterCsr, which under the parallel build overlaps
    // the gather sort on other threads.
    std::atomic<int> scatterCsrs{0};
    std::atomic<long long> scatterCsrMs{0};
    // Device bytes charged by buildScatterCsr; accumulated atomically because the call runs inside
    // the parallel build region, and folded into `bytes` by the constructor once it ends.
    std::atomic<size_t> scatterBytes{0};
    bool csrLogged = false;
    // Serialises the device section of buildScatterCsr (free-memory gate, allocations, uploads)
    // across the parallel build region. The gate is a check-then-allocate on a *global* resource,
    // so leaving it concurrent could let two beams both pass it and oversubscribe the device; the
    // expensive part of the call (the CPU counting sort over 4 keys per record) stays parallel.
    std::mutex csrDeviceMutex;

    ~Impl() { cudaSetDevice(device); }

    // Adjoint CSR: every record contributes to four fluence pixels (its bilinear corners), so the
    // rows are the pixels and each entry is (record index << 2) | corner. The counting sort keeps
    // the contributions of a row in record order, so the sum is reproducible. Built eagerly, from
    // the already voxel-ordered records, so that an allocation failure surfaces at construction
    // time (where FluenceDoseModel can fall back) instead of mid-optimization.
    // Safe to call concurrently for *distinct* beams: the per-beam scratch and the two DeviceBuffers
    // are private to the beam, and the device section is serialised by csrDeviceMutex.
    void buildScatterCsr(BeamInfo& beam, const std::vector<FluenceDoseModel::VoxelRecord>& source) {
        if (!beam.count) return;
        const auto csrStart = std::chrono::steady_clock::now();
        const size_t rows = pixels;
        if (beam.count > (std::numeric_limits<uint32_t>::max() - 1) / 4)
            throw std::runtime_error("CUDA: too many records for a 32-bit adjoint CSR");
        std::vector<uint32_t> keys;
        keys.reserve(4 * beam.count);
        for (const auto& record : source) {
            const uint32_t column = static_cast<uint32_t>(record.fx), row = static_cast<uint32_t>(record.fz);
            for (int corner = 0; corner < 4; ++corner) {
                const uint32_t r = row + (corner >= 2), c = column + (corner & 1);
                keys.push_back(static_cast<uint32_t>(r * width + c));
            }
        }
        std::vector<uint32_t> offsets, indices;
        buildCsr(keys, rows, offsets, indices);   // entries in record order within each row
        const size_t csrBytes = (offsets.size() + indices.size()) * sizeof(uint32_t);
        const std::lock_guard<std::mutex> deviceGuard(csrDeviceMutex);
        // The CSR is an additional structure on top of the residency budget, so it is gated by the
        // actual free device memory (with a margin) rather than the model budget, which the
        // streamed mode sizes to the records alone.
        size_t freeBytes = 0, totalBytes = 0;
        checkCuda(cudaMemGetInfo(&freeBytes, &totalBytes));
        if (csrBytes > freeBytes * 9 / 10)
            throw std::runtime_error("CUDA: insufficient free device memory for the deterministic "
                "adjoint CSR; close other GPU users or reduce the model size");
        // If the second allocation or copy throws, the destructor of BeamInfo releases the first one.
        beam.scatterOffsets.allocate(offsets.size());
        beam.scatterIndices.allocate(indices.size());
        checkCuda(cudaMemcpy(beam.scatterOffsets.data, offsets.data(),
            offsets.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
        checkCuda(cudaMemcpy(beam.scatterIndices.data, indices.data(),
            indices.size() * sizeof(uint32_t), cudaMemcpyHostToDevice));
        // bytes is read outside the build region only; the parallel callers accumulate here and the
        // constructor folds the total in once the region ends.
        scatterBytes.fetch_add(csrBytes, std::memory_order_relaxed);
        scatterCsrs.fetch_add(1, std::memory_order_relaxed);
        scatterCsrMs.fetch_add(std::chrono::duration_cast<std::chrono::milliseconds>(
            std::chrono::steady_clock::now() - csrStart).count(), std::memory_order_relaxed);
    }

    // One-time report of the adjoint CSR cost. The figure is the *aggregate* per-beam time, summed
    // across the parallel build region, so it can exceed the region's wall time (threads overlap,
    // and each call's clock includes the wait on the serialised device section).
    void logCsrCost() {
        if (csrLogged || !scatterCsrs.load(std::memory_order_relaxed)) return;
        csrLogged = true;
        Logger::info("CudaFluenceBackend: adjoint CSR built for " +
            std::to_string(scatterCsrs.load(std::memory_order_relaxed)) + " beams in " +
            std::to_string(scatterCsrMs.load(std::memory_order_relaxed)) +
            " ms total (aggregate per-beam)");
    }

    const FluenceDoseModel::VoxelRecord* records(const BeamInfo& beam) {
        if (!resident && beam.count)
            checkCuda(cudaMemcpy(geometry.data, beam.hostRecords->data(),
                beam.count * sizeof(FluenceDoseModel::VoxelRecord), cudaMemcpyHostToDevice));
        return geometry.data ? geometry.data + (resident ? beam.offset : 0) : nullptr;
    }

    void fft(cufftDoubleComplex* buffer, int direction) {
        checkFft(cufftExecZ2Z(plan.handle, buffer, buffer, direction));
    }
    void bixelForward(BixelLayout& layout, const std::vector<double>& weights);
    void bixelAdjoint(BixelLayout& layout);

    void forward(const BeamInfo& beam) {
        loadImage<<<blocks(pixels), 256>>>(images.data, input.data, pixels);
        fft(input.data, CUFFT_FORWARD);
        for (size_t component = 0; component < 3; ++component) {
            multiplySpectrum<<<blocks(pixels), 256>>>(input.data,
                kernels.data + (beam.slot * 3 + component) * pixels, work.data, pixels, false, false);
            fft(work.data, CUFFT_INVERSE);
            storeImage<<<blocks(pixels), 256>>>(work.data, images.data + component * pixels, pixels);
        }
        gatherDose<<<blocks(beam.count), 256>>>(records(beam), beam.count, images.data, width, dose.data);
        checkCuda(cudaGetLastError());
    }

    void adjoint(BeamInfo& beam) {
        if (forwardOnly)
            throw std::logic_error("CUDA: adjoint gradient requested on a forward-only backend "
                "(the scatter CSR was never built); this is a programming error, the delivered-dose "
                "path must not request gradients");
        const auto* recordData = records(beam);
        checkCuda(cudaMemset(input.data, 0, pixels * sizeof(cufftDoubleComplex)));
        scatterGradient<<<blocks(32 * pixels), 256>>>(beam.scatterOffsets.data, beam.scatterIndices.data,
            recordData, pixels, dose.data, scatter.data);
        for (int component = 0; component < 3; ++component) {
            fft(scatter.data + component * pixels, CUFFT_FORWARD);
            multiplySpectrum<<<blocks(pixels), 256>>>(scatter.data + component * pixels,
                kernels.data + (beam.slot * 3 + component) * pixels, input.data, pixels, true, true);
        }
        fft(input.data, CUFFT_INVERSE);
        storeImage<<<blocks(pixels), 256>>>(input.data, images.data, pixels);
        checkCuda(cudaGetLastError());
    }
};

struct CudaFluenceBackend::BixelLayout {
    int device = 0;
    size_t count = 0;
    double pixelMm = 0.0;
    std::vector<size_t> offsets;
    DeviceBuffer<BixelBox> boxes;
    DeviceBuffer<size_t> pixelOffsets;
    DeviceBuffer<PixelLink> pixelLinks;
    DeviceBuffer<double> values;
    size_t remainingBudget = 0;
    struct Objectives {
        std::vector<std::vector<size_t>> indices;
        std::vector<std::vector<double>> thresholds;
        std::vector<size_t> offsets;
        std::vector<bool> hasThresholds;
        DeviceBuffer<size_t> deviceIndices;
        DeviceBuffer<double> deviceThresholds;
        DeviceBuffer<DoseRank> ranked;
        DeviceBuffer<double> gradient, value, blockPartials;
    };
    std::unique_ptr<Objectives> objectives;
    ~BixelLayout() { cudaSetDevice(device); }
};

CudaFluenceBackend::CudaFluenceBackend(FluenceDoseModel& model, size_t memoryBudgetBytes,
                                       bool forwardOnly)
    : m_impl(std::make_unique<Impl>()) {
    auto& state = *m_impl;
    state.forwardOnly = forwardOnly;
    checkCuda(cudaGetDevice(&state.device));
    state.width = model.m_n;
    state.pixels = model.imagePixels();
    state.voxels = model.numVoxels();
    if (!state.voxels || state.width > static_cast<size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("CUDA: unsupported dose or image dimensions");
    if (model.imagePixels() > std::numeric_limits<uint32_t>::max())
        throw std::invalid_argument("CUDA: image too large for the 32-bit adjoint CSR pixel keys");
    checkFft(cufftCreate(&state.plan.handle));
    checkFft(cufftSetAutoAllocation(state.plan.handle, 0));
    size_t workspaceBytes = 0;
    checkFft(cufftMakePlan2d(state.plan.handle, static_cast<int>(state.width),
        static_cast<int>(state.width), CUFFT_Z2Z, &workspaceBytes));
    size_t freeBytes = 0, totalBytes = 0;
    checkCuda(cudaMemGetInfo(&freeBytes, &totalBytes));
    const size_t budget = memoryBudgetBytes ? std::min(memoryBudgetBytes, freeBytes * 8 / 10) : freeBytes * 7 / 10;
    state.budget = budget;
    const size_t kernelElements = model.m_spectra.size() * 3 * state.pixels;
    // input + work + the 3-plane scatter buffer.
    const size_t fixedBytes = workspaceBytes + (kernelElements + 5 * state.pixels) * sizeof(cufftDoubleComplex) +
        3 * state.pixels * sizeof(float) + state.voxels * sizeof(double);
    size_t totalRecords = 0, maxRecords = 0;
    for (const auto& beam : model.m_beams) {
        totalRecords += beam.records->size();
        maxRecords = std::max(maxRecords, beam.records->size());
    }
    if (fixedBytes > budget || maxRecords > (budget - fixedBytes) / sizeof(FluenceDoseModel::VoxelRecord)) {
        const size_t needBytes = fixedBytes + maxRecords * sizeof(FluenceDoseModel::VoxelRecord);
        throw std::runtime_error("CUDA memory budget cannot hold model (need " +
            std::to_string(needBytes / (1024 * 1024)) + " MiB, free " +
            std::to_string(freeBytes / (1024 * 1024)) + " MiB, budget " +
            std::to_string(budget / (1024 * 1024)) + " MiB) - OptiRad requires CUDA for dose "
            "calculation; increase --gpu-memory-mb or close GPU apps");
    }
    state.resident = totalRecords <= (budget - fixedBytes) / sizeof(FluenceDoseModel::VoxelRecord);
    state.bytes = fixedBytes + (state.resident ? totalRecords : maxRecords) * sizeof(FluenceDoseModel::VoxelRecord);
    state.fftWorkspace.allocate(workspaceBytes);
    checkFft(cufftSetWorkArea(state.plan.handle, state.fftWorkspace.data));
    state.kernels.allocate(kernelElements);
    state.input.allocate(state.pixels);
    state.work.allocate(state.pixels);
    state.scatter.allocate(3 * state.pixels);
    state.images.allocate(3 * state.pixels);
    state.dose.allocate(state.voxels);
    state.geometry.allocate(state.resident ? totalRecords : maxRecords);
    std::vector<cufftDoubleComplex> spectrum(state.pixels);
    for (size_t slot = 0; slot < model.m_spectra.size(); ++slot) {
        for (size_t component = 0; component < 3; ++component) {
            for (size_t index = 0; index < state.pixels; ++index)
                spectrum[index] = {model.m_spectra[slot].re[component][index], model.m_spectra[slot].im[component][index]};
            checkCuda(cudaMemcpy(state.kernels.data + (slot * 3 + component) * state.pixels,
                spectrum.data(), state.pixels * sizeof(cufftDoubleComplex), cudaMemcpyHostToDevice));
        }
    }
    // Store each beam's records in voxel order (stable: ties keep the build order) so the gather
    // kernel sums each voxel's records in a fixed order, and build the adjoint CSR eagerly so any
    // allocation failure lands here, where FluenceDoseModel can fall back to CPU. The gather CSR
    // costs a host counting sort per beam and no extra device memory.
    //
    // The sort is embarrassingly parallel across beams and dominates the loop (28.6 s for 616 M
    // records on one core), so it runs under OpenMP. Each iteration touches only its own beam:
    // its BeamInfo slot, its slice of the resident geometry buffer, and (streamed mode) its own
    // element of model.m_beams. Offsets are a prefix sum computed *before* the region, since the
    // uploads need other beams' offsets. permuteByVoxel is stable and per-beam order is preserved,
    // so the record bytes are bitwise identical to a serial build at any thread count.
    //
    // Device calls inside the region are the resident-mode cudaMemcpy (disjoint destinations,
    // serialised by the runtime on the default stream) and buildScatterCsr's cudaMalloc/cudaMemcpy;
    // both are thread-safe and need no per-thread stream, because nothing here is asynchronous.
    //
    // Host memory is bounded by (threads x one in-flight beam). The working set per beam is the
    // permuted copy (~72 MiB for a 3.1 M-record beam) plus permuteByVoxel's counting-sort histogram
    // and cursor, which are sized by the *voxel grid*, not the record count (~110 MiB each on the
    // 28.9 M-voxel clinical grid) — so ~300 MiB per thread, not just the record copy. Measured peak
    // RSS on Burdenko-001 (3 interleaved rounds): 15.62 GiB at 1 thread vs 18.66 GiB at 8 (+3.04
    // GiB, the remainder being glibc per-thread arenas); the serial baseline at the same 8 threads
    // peaks at 17.70 GiB, so the parallel region itself adds ~0.96 GiB. Acceptable on a 62 GB
    // planning host; the cap below keeps it bounded on hosts with more cores.
    const auto csrStart = std::chrono::steady_clock::now();
    const size_t beamCount = model.m_beams.size();
    std::vector<size_t> beamOffsets(beamCount + 1, 0);
    for (size_t i = 0; i < beamCount; ++i)
        beamOffsets[i + 1] = beamOffsets[i] + model.m_beams[i].records->size();
    state.beams.resize(beamCount);
    // An exception must not escape an OpenMP region (it terminates the process), so the first one
    // is captured and rethrown serially below; the flag lets the remaining iterations bail out.
    std::exception_ptr firstError;
    std::mutex errorMutex;
    std::atomic<bool> failed{false};
    // Cap the region's thread count by host memory. Each in-flight beam's working set is the
    // permuted copy plus permuteByVoxel's histogram and cursor, and those two vectors are sized by
    // the *voxel grid*, not the record count: ~8 bytes/voxel + 24 bytes/record (measured: 8 M
    // records on a 1 M-voxel grid = 544 MB, the same 8 M records on the 28.9 M-voxel clinical grid
    // = 2 160 MB). With numThreads defaulting to all cores, a 96-core host would ask for tens of
    // GB of transient memory and the OOM killer would reap the process mid-optimization (overcommit
    // means no catchable bad_alloc). Rule: threads <= MemAvailable/2 / perThread (floor 1), and a
    // hard cap of 16 — measured scaling is only ~4.7x at 8 threads on the clinical grid
    // (random-write-bound scatter), so more threads buy little anyway. If MemAvailable cannot be
    // read, the memory cap is skipped (the 16 cap still bounds the region).
    int buildThreads = 1;
#ifdef _OPENMP
    buildThreads = std::max(1, std::min(omp_get_max_threads(), static_cast<int>(beamCount)));
    const size_t perThread = 8 * state.voxels + 24 * maxRecords + (1 << 20);
    std::ifstream memInfo("/proc/meminfo");
    std::string memLine;
    long long memAvailableKiB = 0;
    while (std::getline(memInfo, memLine))
        if (std::sscanf(memLine.c_str(), "MemAvailable: %lld kB", &memAvailableKiB) == 1) break;
    if (memAvailableKiB > 0) {
        const size_t cap = std::max<size_t>(1, static_cast<size_t>(memAvailableKiB) * 1024 / 2 / perThread);
        buildThreads = static_cast<int>(std::min<size_t>(buildThreads, std::min<size_t>(cap, 16)));
    } else {
        buildThreads = std::min(buildThreads, 16);
    }
#endif
#pragma omp parallel for schedule(dynamic, 1) num_threads(buildThreads)
    for (long beamIndex = 0; beamIndex < static_cast<long>(beamCount); ++beamIndex) {
        if (failed.load(std::memory_order_relaxed)) continue;
        try {
            // Every OpenMP thread starts on device 0; re-select the backend's device so the
            // region's cudaMalloc/cudaMemcpy target the same device Impl::device allocated on
            // (matches ~Impl and the public methods, which all re-set it).
            checkCuda(cudaSetDevice(state.device));
            const size_t index = static_cast<size_t>(beamIndex);
            const auto& beam = model.m_beams[index];
            Impl::BeamInfo& info = state.beams[index];
            info.slot = beam.kernelSlot;
            info.offset = beamOffsets[index];
            info.count = beam.records->size();
            // Reject out-of-range voxels here: gatherDose writes dose[voxel] without bounds checks, and
            // permuteByVoxel sizes its host histogram by the largest voxel id, so one corrupt record
            // would otherwise mean an out-of-bounds write or a huge allocation.
            for (const auto& record : *beam.records)
                if (static_cast<size_t>(record.voxel) >= state.voxels)
                    throw std::invalid_argument("CUDA: dose record references a voxel outside the model");
            auto ordered = permuteByVoxel(*beam.records);
            // The adjoint CSR is only ever read by Impl::adjoint; forward-only mode skips its ~40 MiB
            // per beam entirely (this is what OOM'd the 374-beam clinical case).
            if (!state.forwardOnly) state.buildScatterCsr(info, ordered);
            if (state.resident && info.count)
                checkCuda(cudaMemcpy(state.geometry.data + info.offset, ordered.data(),
                    info.count * sizeof(FluenceDoseModel::VoxelRecord), cudaMemcpyHostToDevice));
            if (!state.resident) {
                if (state.forwardOnly) {
                    // Streamed + forward-only: the model never needs its build-order records again
                    // (CPU paths are dead once CUDA is live), so share the voxel-ordered copy instead
                    // of keeping both. Impl::records() then uploads from the same vector the model
                    // counts in memoryBytes().
                    // Distinct vector elements, no reallocation: per-element writes are race-free.
                    model.m_beams[index].records =
                        std::make_shared<const std::vector<FluenceDoseModel::VoxelRecord>>(std::move(ordered));
                    info.hostRecords = model.m_beams[index].records;
                } else {
                    info.hostRecords = std::make_shared<const std::vector<FluenceDoseModel::VoxelRecord>>(
                        std::move(ordered));
                }
            }
        } catch (...) {
            // First-captured wins, so if two beams throw *different* exception types
            // concurrently, which message surfaces is schedule-dependent. Not normalised: the
            // out-of-range invalid_argument is the only per-beam throw and its message is
            // identical across beams, so the common case is deterministic.
            failed.store(true, std::memory_order_relaxed);
            const std::lock_guard<std::mutex> guard(errorMutex);
            if (!firstError) firstError = std::current_exception();
        }
    }
    if (firstError) std::rethrow_exception(firstError);
    // buildScatterCsr charges its device bytes atomically while the region is live; fold them in
    // now that no caller remains, so createBixelLayout's budget check sees the same total as before.
    state.bytes += state.scatterBytes.load(std::memory_order_relaxed);
    // Serially, the adjoint CSR time was subtracted from this line so it reported the sort alone.
    // The two phases now overlap inside one region, so the subtraction would be meaningless (and
    // could go negative); the line reports the region's wall time and the thread count that produced
    // it, and logCsrCost() still reports the adjoint CSR's aggregate cost separately.
    const long long loopMs = std::chrono::duration_cast<std::chrono::milliseconds>(
        std::chrono::steady_clock::now() - csrStart).count();
    Logger::info("CudaFluenceBackend: gather CSR build region took " + std::to_string(loopMs) +
        " ms for " + std::to_string(totalRecords) + " records using " + std::to_string(buildThreads) +
        " thread" + (buildThreads == 1 ? "" : "s") + " (includes the overlapped adjoint CSR)");
    state.logCsrCost();
}

CudaFluenceBackend::~CudaFluenceBackend() = default;
size_t CudaFluenceBackend::memoryBytes() const { return m_impl->bytes; }
bool CudaFluenceBackend::geometryResident() const { return m_impl->resident; }

std::shared_ptr<CudaFluenceBackend::BixelLayout> CudaFluenceBackend::createBixelLayout(
    const Stf& stf, double pixelMm, double boxMm) {
    auto& state = *m_impl;
    std::lock_guard<std::mutex> guard(state.mutex);
    checkCuda(cudaSetDevice(state.device));
    auto layout = std::make_shared<BixelLayout>();
    layout->device = state.device;
    layout->pixelMm = pixelMm;
    std::vector<BixelBox> boxes;
    layout->offsets.push_back(0);
    for (const auto& beam : stf.getBeams()) {
        for (const auto& ray : beam.getRays()) {
            if (ray.getNumOfBixels() != 1) throw std::invalid_argument("CUDA bixel mapping requires photon rays");
            const auto position = ray.getRayPosBev();
            boxes.push_back({position[0] - boxMm * 0.5, position[0] + boxMm * 0.5,
                position[2] - boxMm * 0.5, position[2] + boxMm * 0.5});
        }
        layout->offsets.push_back(boxes.size());
    }
    layout->count = boxes.size();
    std::vector<size_t> pixelOffsets;
    std::vector<PixelLink> pixelLinks;
    for (size_t beam = 0; beam < state.beams.size(); ++beam) {
        std::vector<std::vector<PixelLink>> links(state.pixels);
        for (size_t bixel = layout->offsets[beam]; bixel < layout->offsets[beam + 1]; ++bixel) {
            const auto box = boxes[bixel];
            const long half = static_cast<long>(state.width / 2);
            const long columnStart = std::max(0L, static_cast<long>(std::floor(box.left / pixelMm + half - 0.5)));
            const long columnStop = std::min(static_cast<long>(state.width) - 1, static_cast<long>(std::ceil(box.right / pixelMm + half + 0.5)));
            const long rowStart = std::max(0L, static_cast<long>(std::floor(box.bottom / pixelMm + half - 0.5)));
            const long rowStop = std::min(static_cast<long>(state.width) - 1, static_cast<long>(std::ceil(box.top / pixelMm + half + 0.5)));
            for (long row = rowStart; row <= rowStop; ++row) {
                const double centerZ = (row - half) * pixelMm;
                const double overlapZ = std::max(0.0, std::min(box.top, centerZ + pixelMm * 0.5) - std::max(box.bottom, centerZ - pixelMm * 0.5)) / pixelMm;
                for (long column = columnStart; column <= columnStop; ++column) {
                    const double centerX = (column - half) * pixelMm;
                    const double overlapX = std::max(0.0, std::min(box.right, centerX + pixelMm * 0.5) - std::max(box.left, centerX - pixelMm * 0.5)) / pixelMm;
                    if (overlapX > 0.0 && overlapZ > 0.0)
                        links[row * state.width + column].push_back({bixel, overlapX, overlapZ});
                }
            }
        }
        for (const auto& contributors : links) {
            pixelOffsets.push_back(pixelLinks.size());
            pixelLinks.insert(pixelLinks.end(), contributors.begin(), contributors.end());
        }
        pixelOffsets.push_back(pixelLinks.size());
    }
    const size_t layoutBytes = layout->count * (sizeof(BixelBox) + sizeof(double)) +
        pixelOffsets.size() * sizeof(size_t) + pixelLinks.size() * sizeof(PixelLink);
    // The adjoint CSR charges bytes but is gated on free device memory, not the budget, so the
    // used total can exceed it; clamp instead of wrapping the comparison into a huge budget.
    const size_t remaining = state.bytes < state.budget ? state.budget - state.bytes : 0;
    if (layoutBytes > remaining) {
        size_t freeBytes = 0, totalBytes = 0;
        checkCuda(cudaMemGetInfo(&freeBytes, &totalBytes));
        throw std::runtime_error("CUDA memory budget cannot hold bixel layout (need " +
            std::to_string(layoutBytes / (1024 * 1024)) + " MiB, remaining " +
            std::to_string(remaining / (1024 * 1024)) + " MiB, free " +
            std::to_string(freeBytes / (1024 * 1024)) + " MiB) - OptiRad requires CUDA for dose "
            "calculation; increase --gpu-memory-mb or close GPU apps");
    }
    layout->remainingBudget = remaining - layoutBytes;
    layout->boxes.allocate(layout->count);
    layout->values.allocate(layout->count);
    layout->pixelOffsets.allocate(pixelOffsets.size());
    layout->pixelLinks.allocate(pixelLinks.size());
    if (!pixelOffsets.empty()) checkCuda(cudaMemcpy(layout->pixelOffsets.data, pixelOffsets.data(),
        pixelOffsets.size() * sizeof(size_t), cudaMemcpyHostToDevice));
    if (!pixelLinks.empty()) checkCuda(cudaMemcpy(layout->pixelLinks.data, pixelLinks.data(),
        pixelLinks.size() * sizeof(PixelLink), cudaMemcpyHostToDevice));
    if (layout->count) checkCuda(cudaMemcpy(layout->boxes.data, boxes.data(),
        layout->count * sizeof(BixelBox), cudaMemcpyHostToDevice));
    return layout;
}

void CudaFluenceBackend::Impl::bixelForward(BixelLayout& layout, const std::vector<double>& weights) {
    auto& state = *this;
    if (weights.size() != layout.count) throw std::invalid_argument("CUDA: bad bixel weight count");
    if (layout.count) checkCuda(cudaMemcpy(layout.values.data, weights.data(), layout.count * sizeof(double), cudaMemcpyHostToDevice));
    checkCuda(cudaMemset(state.dose.data, 0, state.voxels * sizeof(double)));
    for (size_t beam = 0; beam < state.beams.size(); ++beam) {
        const size_t begin = layout.offsets[beam], count = layout.offsets[beam + 1] - begin;
        if (!count || !state.beams[beam].count) continue;
        if (std::none_of(weights.begin() + begin, weights.begin() + begin + count,
            [](double weight) { return weight != 0.0; })) continue;
        rasterizeBixels<<<blocks(state.pixels), 256>>>(layout.pixelOffsets.data + beam * (state.pixels + 1),
            layout.pixelLinks.data, layout.values.data, state.pixels, state.images.data);
        state.forward(state.beams[beam]);
    }
}

std::vector<double> CudaFluenceBackend::computeBixelDose(BixelLayout& layout, const std::vector<double>& weights) {
    auto& state = *m_impl;
    std::lock_guard<std::mutex> guard(state.mutex);
    checkCuda(cudaSetDevice(state.device));
    state.bixelForward(layout, weights);
    std::vector<double> result(state.voxels);
    checkCuda(cudaMemcpy(result.data(), state.dose.data, state.voxels * sizeof(double), cudaMemcpyDeviceToHost));
    return result;
}

void CudaFluenceBackend::Impl::bixelAdjoint(BixelLayout& layout) {
    auto& state = *this;
    if (layout.count) checkCuda(cudaMemset(layout.values.data, 0, layout.count * sizeof(double)));
    for (size_t beam = 0; beam < state.beams.size(); ++beam) {
        const size_t begin = layout.offsets[beam], count = layout.offsets[beam + 1] - begin;
        if (!count || !state.beams[beam].count) continue;
        state.adjoint(state.beams[beam]);
        gatherBixels<<<blocks(count), 256>>>(layout.boxes.data + begin, count, state.width,
            layout.pixelMm, state.images.data, layout.values.data + begin);
        checkCuda(cudaGetLastError());
    }
}

void CudaFluenceBackend::accumulateBixelGradient(BixelLayout& layout, const std::vector<double>& voxelGradient,
                                               std::vector<double>& gradient) {
    auto& state = *m_impl;
    if (state.forwardOnly)
        throw std::logic_error("CUDA: bixel gradient requested on a forward-only backend (the "
            "scatter CSR was never built); this is a programming error");
    std::lock_guard<std::mutex> guard(state.mutex);
    checkCuda(cudaSetDevice(state.device));
    if (voxelGradient.size() != state.voxels || gradient.size() != layout.count)
        throw std::invalid_argument("CUDA: bad bixel gradient dimensions");
    checkCuda(cudaMemcpy(state.dose.data, voxelGradient.data(), state.voxels * sizeof(double), cudaMemcpyHostToDevice));
    state.bixelAdjoint(layout);
    std::vector<double> contribution(layout.count);
    if (layout.count) checkCuda(cudaMemcpy(contribution.data(), layout.values.data,
        layout.count * sizeof(double), cudaMemcpyDeviceToHost));
    for (size_t bixel = 0; bixel < layout.count; ++bixel) gradient[bixel] += contribution[bixel];
}

bool CudaFluenceBackend::evaluateObjectives(BixelLayout& layout, const std::vector<double>& weights,
    const std::vector<DoseObjectiveSpec>& objectives, double& value, std::vector<double>& gradient,
    bool needGradient) {
    auto& state = *m_impl;
    if (needGradient && state.forwardOnly)
        throw std::logic_error("CUDA: objective gradient requested on a forward-only backend (the "
            "scatter CSR was never built); this is a programming error");
    std::lock_guard<std::mutex> guard(state.mutex);
    checkCuda(cudaSetDevice(state.device));
    bool cached = layout.objectives && layout.objectives->indices.size() == objectives.size();
    size_t totalIndices = 0, maxIndices = 0;
    for (size_t index = 0; index < objectives.size(); ++index) {
        const auto& objective = objectives[index];
        if (objective.type < 0 || objective.type > 4 || objective.volumeFraction < 0.0 || objective.volumeFraction > 1.0)
            return false;
        if (!objective.thresholds.empty() && objective.thresholds.size() != objective.indices.size()) return false;
        if (cached && (layout.objectives->indices[index] != objective.indices ||
                       layout.objectives->thresholds[index] != objective.thresholds)) cached = false;
        totalIndices += objective.indices.size();
        maxIndices = std::max(maxIndices, objective.indices.size());
    }
    if (!cached) {
        const size_t bytes = totalIndices * (sizeof(size_t) + sizeof(double)) + maxIndices * sizeof(DoseRank) * 3 +
            (state.voxels + 1) * sizeof(double) + ((maxIndices + 255) / 256 + 1) * sizeof(double);
        if (bytes > layout.remainingBudget) return false;
        layout.objectives.reset();
        auto workspace = std::make_unique<BixelLayout::Objectives>();
        std::vector<size_t> indices;
        std::vector<double> thresholds;
        workspace->offsets.push_back(0);
        for (const auto& objective : objectives) {
            workspace->indices.push_back(objective.indices);
            workspace->thresholds.push_back(objective.thresholds);
            workspace->hasThresholds.push_back(!objective.thresholds.empty());
            std::vector<size_t> valid;
            for (size_t i = 0; i < objective.indices.size(); ++i) {
                if (objective.indices[i] >= state.voxels) continue;
                valid.push_back(objective.indices[i]);
                thresholds.push_back(objective.thresholds.empty() ? objective.threshold : objective.thresholds[i]);
            }
            auto unique = valid;
            std::sort(unique.begin(), unique.end());
            if (std::adjacent_find(unique.begin(), unique.end()) != unique.end()) return false;
            indices.insert(indices.end(), valid.begin(), valid.end());
            workspace->offsets.push_back(indices.size());
        }
        workspace->deviceIndices.allocate(indices.size());
        workspace->deviceThresholds.allocate(thresholds.size());
        if (!thresholds.empty()) checkCuda(cudaMemcpy(workspace->deviceThresholds.data, thresholds.data(),
            thresholds.size() * sizeof(double), cudaMemcpyHostToDevice));
        workspace->ranked.allocate(maxIndices);
        workspace->gradient.allocate(state.voxels);
        workspace->value.allocate(1);
        workspace->blockPartials.allocate((maxIndices + 255) / 256 + 1);
        if (!indices.empty()) checkCuda(cudaMemcpy(workspace->deviceIndices.data, indices.data(),
            indices.size() * sizeof(size_t), cudaMemcpyHostToDevice));
        layout.objectives = std::move(workspace);
    }
    auto& workspace = *layout.objectives;
    state.bixelForward(layout, weights);
    checkCuda(cudaMemset(workspace.gradient.data, 0, state.voxels * sizeof(double)));
    checkCuda(cudaMemset(workspace.value.data, 0, sizeof(double)));
    for (size_t index = 0; index < objectives.size(); ++index) {
        const auto& objective = objectives[index];
        const size_t offset = workspace.offsets[index], count = workspace.offsets[index + 1] - offset;
        if (!count) continue;
        const size_t* indices = workspace.deviceIndices.data + offset;
        size_t begin = 0, end = count;
        // Every objective is a mean over its voxels.
        const double scale = objective.weight / static_cast<double>(objective.indices.size());
        if (objective.type >= 3) {
            rankDoses<<<blocks(count), 256>>>(indices, count, state.dose.data, workspace.ranked.data);
            auto ranked = thrust::device_pointer_cast(workspace.ranked.data);
            thrust::sort(ranked, ranked + count, DoseRankLess{});
            if (objective.type == 3) begin = static_cast<size_t>(std::floor((1.0 - objective.volumeFraction) * count));
            else end = count - std::min(count, static_cast<size_t>(std::ceil(objective.volumeFraction * count)));
        }
        const double* thresholds = workspace.hasThresholds[index] ? workspace.deviceThresholds.data + offset : nullptr;
        const unsigned objectiveBlocks = blocks(count);
        doseObjective<<<objectiveBlocks, 256>>>(indices, workspace.ranked.data, count, begin, end, objective.type,
            objective.threshold, thresholds, scale, state.dose.data, workspace.gradient.data,
            workspace.blockPartials.data);
        reduceValue<<<1, 256>>>(workspace.blockPartials.data, objectiveBlocks, workspace.value.data);
    }
    checkCuda(cudaGetLastError());
    checkCuda(cudaMemcpy(&value, workspace.value.data, sizeof(double), cudaMemcpyDeviceToHost));
    if (!needGradient) { gradient.clear(); return true; }
    checkCuda(cudaMemcpy(state.dose.data, workspace.gradient.data, state.voxels * sizeof(double), cudaMemcpyDeviceToDevice));
    state.bixelAdjoint(layout);
    gradient.resize(layout.count);
    if (layout.count) checkCuda(cudaMemcpy(gradient.data(), layout.values.data, layout.count * sizeof(double), cudaMemcpyDeviceToHost));
    return true;
}

std::vector<double> CudaFluenceBackend::computeDose(const std::vector<std::vector<float>>& fluence) {
    auto& state = *m_impl;
    std::lock_guard<std::mutex> guard(state.mutex);
    checkCuda(cudaSetDevice(state.device));
    checkCuda(cudaMemset(state.dose.data, 0, state.voxels * sizeof(double)));
    for (size_t beamIndex = 0; beamIndex < state.beams.size(); ++beamIndex) {
        if (fluence[beamIndex].empty()) continue;
        const auto& beam = state.beams[beamIndex];
        if (!beam.count) continue;
        const auto* records = state.records(beam);
        checkCuda(cudaMemcpy(state.images.data, fluence[beamIndex].data(), state.pixels * sizeof(float), cudaMemcpyHostToDevice));
        loadImage<<<blocks(state.pixels), 256>>>(state.images.data, state.input.data, state.pixels);
        state.fft(state.input.data, CUFFT_FORWARD);
        for (size_t component = 0; component < 3; ++component) {
            multiplySpectrum<<<blocks(state.pixels), 256>>>(state.input.data,
                state.kernels.data + (beam.slot * 3 + component) * state.pixels, state.work.data, state.pixels, false, false);
            state.fft(state.work.data, CUFFT_INVERSE);
            storeImage<<<blocks(state.pixels), 256>>>(state.work.data, state.images.data + component * state.pixels, state.pixels);
        }
        gatherDose<<<blocks(beam.count), 256>>>(records, beam.count, state.images.data, state.width, state.dose.data);
        checkCuda(cudaGetLastError());
    }
    std::vector<double> result(state.voxels);
    checkCuda(cudaMemcpy(result.data(), state.dose.data, state.voxels * sizeof(double), cudaMemcpyDeviceToHost));
    return result;
}

std::vector<std::vector<float>> CudaFluenceBackend::computeGradient(const std::vector<double>& voxelGradient) {
    auto& state = *m_impl;
    if (state.forwardOnly)
        throw std::logic_error("CUDA: gradient requested on a forward-only backend (the scatter CSR "
            "was never built); this is a programming error, the delivered-dose path must not "
            "request gradients");
    std::lock_guard<std::mutex> guard(state.mutex);
    checkCuda(cudaSetDevice(state.device));
    checkCuda(cudaMemcpy(state.dose.data, voxelGradient.data(), state.voxels * sizeof(double), cudaMemcpyHostToDevice));
    std::vector<std::vector<float>> result(state.beams.size(), std::vector<float>(state.pixels, 0.0f));
    for (size_t beamIndex = 0; beamIndex < state.beams.size(); ++beamIndex) {
        auto& beam = state.beams[beamIndex];
        if (!beam.count) continue;
        const auto* records = state.records(beam);
        checkCuda(cudaMemset(state.input.data, 0, state.pixels * sizeof(cufftDoubleComplex)));
        scatterGradient<<<blocks(32 * state.pixels), 256>>>(beam.scatterOffsets.data,
            beam.scatterIndices.data, records, state.pixels, state.dose.data, state.scatter.data);
        for (int component = 0; component < 3; ++component) {
            state.fft(state.scatter.data + component * state.pixels, CUFFT_FORWARD);
            multiplySpectrum<<<blocks(state.pixels), 256>>>(state.scatter.data + component * state.pixels,
                state.kernels.data + (beam.slot * 3 + component) * state.pixels, state.input.data, state.pixels, true, true);
        }
        state.fft(state.input.data, CUFFT_INVERSE);
        storeImage<<<blocks(state.pixels), 256>>>(state.input.data, state.images.data, state.pixels);
        checkCuda(cudaGetLastError());
        checkCuda(cudaMemcpy(result[beamIndex].data(), state.images.data, state.pixels * sizeof(float), cudaMemcpyDeviceToHost));
    }
    return result;
}

} // namespace optirad