#include "CudaRayTracer.hpp"
#include <cuda_runtime.h>
#include <math_constants.h>
#include <algorithm>
#include <atomic>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>

namespace optirad {
namespace {

void checkError(cudaError_t status, const char* site) {
    if (status != cudaSuccess) {
        // Clear the sticky error so the failed call cannot be misattributed to the next
        // unrelated cudaGetLastError() elsewhere (e.g. CudaDirectDose) before throwing.
        cudaGetLastError();
        throw std::runtime_error(std::string("CUDA ray tracing: ") + site + ": " + cudaGetErrorString(status));
    }
}
#define check(expr) checkError((expr), #expr)

// Grow-only device buffer: allocated on first need and doubled when a larger call arrives, never
// shrunk or freed between calls. A cudaFree is a full-device synchronisation, so the former
// per-call malloc/free serialised the concurrent per-beam traces of
// PencilBeamEngine::buildFluenceModel on the whole GPU.
template<class Value> struct Buffer {
    Value* data = nullptr;
    size_t capacity = 0;
    ~Buffer() { if (data) cudaFree(data); }
    void reserve(size_t count) {
        if (count <= capacity) return;
        size_t grown = capacity ? capacity : 1024;
        while (grown < count) grown *= 2;
        if (data) cudaFree(data);
        // Clear before allocating so a throwing check() cannot leave a stale pointer/capacity.
        data = nullptr;
        capacity = 0;
        check(cudaMalloc(reinterpret_cast<void**>(&data), grown * sizeof(Value)));
        capacity = grown;
    }
};

// Pinned host staging for the async H2D/D2H copies of one slot. cudaFreeHost synchronises the
// device, so growing one is a rare (logarithmic in the largest beam) serialisation point; the
// alternative - leaking the pages until process exit - is not worth it at these sizes.
template<class Value> struct PinnedBuffer {
    Value* data = nullptr;
    size_t capacity = 0;
    ~PinnedBuffer() { if (data) cudaFreeHost(data); }
    void reserve(size_t count) {
        if (count <= capacity) return;
        size_t grown = capacity ? capacity : 1024;
        while (grown < count) grown *= 2;
        if (data) cudaFreeHost(data);
        // Clear before allocating so a throwing check() cannot leave a stale pointer/capacity.
        data = nullptr;
        capacity = 0;
        check(cudaHostAlloc(reinterpret_cast<void**>(&data), grown * sizeof(Value), cudaHostAllocDefault));
        capacity = grown;
    }
};

struct TraceGrid {
    int dimensions[3];
    double spacing[3], origin[3], inverse[9];
};

struct Point { double coordinate[3]; };

// Is `axis` still crossing planes? Same index-range test the division form applied per step; the
// incremental form uses it once per axis to seed, and once per crossing to retire, its +inf sentinel.
__device__ __forceinline__ bool aliveAxis(int axis, const int* increment, const int* current, const int* last) {
    return !((increment[axis] > 0 && current[axis] > last[axis]) ||
             (increment[axis] < 0 && current[axis] < last[axis]));
}

__global__ void traceDepths(TraceGrid grid, Point source, const Point* targets, size_t count,
                            const double* density, double* output) {
    const size_t ray = blockIdx.x * blockDim.x + threadIdx.x;
    if (ray >= count) return;
    double direction[3], distanceSquared = 0.0;
    for (int axis = 0; axis < 3; ++axis) {
        direction[axis] = targets[ray].coordinate[axis] - source.coordinate[axis];
        distanceSquared += direction[axis] * direction[axis];
    }
    output[ray] = 0.0;
    const double distance = sqrt(distanceSquared);
    if (distance < 1e-10) return;
    double alphaMin = 0.0, alphaMax = 1.0;
    int currentPlane[3] = {0, 0, 0}, lastPlane[3] = {-1, -1, -1}, increment[3] = {1, 1, 1};
    bool hasPlanes = false;
    for (int axis = 0; axis < 3; ++axis) {
        const double delta = direction[axis];
        if (fabs(delta) < 1e-12) continue;
        const double first = (grid.origin[axis] - grid.spacing[axis] * 0.5 - source.coordinate[axis]) / delta;
        const double last = (grid.origin[axis] + (grid.dimensions[axis] - 0.5) * grid.spacing[axis] - source.coordinate[axis]) / delta;
        alphaMin = fmax(alphaMin, fmin(first, last));
        alphaMax = fmin(alphaMax, fmax(first, last));
        if (alphaMin >= alphaMax) return;
        const double low = source.coordinate[axis] + (delta > 0.0 ? alphaMin : alphaMax) * delta;
        const double high = source.coordinate[axis] + (delta > 0.0 ? alphaMax : alphaMin) * delta;
        const int begin = max(0, static_cast<int>(ceil((low - grid.origin[axis] + grid.spacing[axis] * 0.5) / grid.spacing[axis])));
        const int end = min(grid.dimensions[axis], static_cast<int>(floor((high - grid.origin[axis] + grid.spacing[axis] * 0.5) / grid.spacing[axis])));
        increment[axis] = delta > 0.0 ? 1 : -1;
        currentPlane[axis] = delta > 0.0 ? begin : end;
        lastPlane[axis] = delta > 0.0 ? end : begin;
        if (begin <= end) hasPlanes = true;
        else { currentPlane[axis] = 0; lastPlane[axis] = -1; increment[axis] = 1; }
    }
    if (!hasPlanes) return;
    // Incremental DDA. Crossing an axis plane always advances alpha by exactly one voxel spacing along
    // the ray, so the walk needs one division per axis here instead of three per step: nextAlpha holds
    // the current crossing of each axis (still the division form, so the first crossing stays exact) and
    // every step advances the selected one by stepAlpha = spacing / |direction|. The exhausted axes
    // carry +inf, which the min below can never select, replacing the per-step index-range test.
    // The recurrence accumulates rounding the division form does not. Measured over the Burdenko-001
    // arc (86.7 M rays of a real CT grid, walks up to ~1230 steps): 0.51 % of depths stay bitwise
    // identical, max relative deviation 5.6e-10, RMS 7.4e-13. VoxelRecord::d is a float, whose ULP at
    // these depths is ~6e-8 relative: the deviation is ~100x finer than that at the worst ray and
    // ~1e5x finer at the RMS. So it takes a near-tie to matter, and only 0.0003 % of rays (255 of
    // 86.7 M) do flip the record rounding by 1 ULP; the delivered dose grid is 99.9995 % bitwise
    // unchanged. See docs/dose.md for the dose and gamma consequences.
    double nextAlpha[3], stepAlpha[3];
    for (int axis = 0; axis < 3; ++axis) {
        nextAlpha[axis] = CUDART_INF;
        stepAlpha[axis] = 0.0;
        if (!aliveAxis(axis, increment, currentPlane, lastPlane)) continue;
        stepAlpha[axis] = grid.spacing[axis] / fabs(direction[axis]);
        nextAlpha[axis] = (grid.origin[axis] + (currentPlane[axis] - 0.5) * grid.spacing[axis] -
            source.coordinate[axis]) / direction[axis];
    }
    bool takeMin = true, takeMax = true, hasPrevious = false;
    double previous = 0.0, cumulative = 0.0, midpointDepth = 0.0;
    const int maxSteps = grid.dimensions[0] + grid.dimensions[1] + grid.dimensions[2] + 8;
    for (int step = 0; step < maxSteps; ++step) {
        double next = CUDART_INF;
        int selected = -1;
        for (int axis = 0; axis < 3; ++axis) {
            if (nextAlpha[axis] < next) { next = nextAlpha[axis]; selected = axis; }
        }
        // Strict '<' keeps a crossing exactly tied with a boundary on the axis rather than the boundary:
        // the axis consumes that alpha as its own crossing and the boundary flag is consumed at the same
        // alpha on the following step, which the equal-alpha dedupe below skips without losing a slab.
        // '<=' defers the axis instead and is bitwise identical (verified over 86.7 M clinical rays), so
        // the tie direction is not load-bearing -- consuming each boundary event exactly once is. A
        // boundary that consumed its alpha without setting `selected` would break the walk outright;
        // ties are reachable exactly (a ray entering through a grid face) and are pinned by
        // CudaRayTracerTest.CrossingsTiedWithTheEntryAndExitPlanesKeepEverySlab.
        if (takeMin && alphaMin < next) { next = alphaMin; selected = 3; }
        if (takeMax && alphaMax < next) { next = alphaMax; selected = 4; }
        if (selected < 0) break;
        if (selected < 3) {
            currentPlane[selected] += increment[selected];
            // next is exactly the selected axis's crossing here: the alphaMin/alphaMax overrides above
            // use strict '<', so they only win when they are strictly smaller and set selected >= 3.
            nextAlpha[selected] = aliveAxis(selected, increment, currentPlane, lastPlane)
                ? next + stepAlpha[selected] : CUDART_INF;
        } else if (selected == 3) takeMin = false;
        else takeMax = false;
        if (hasPrevious && fabs(next - previous) < 1e-12) continue;
        if (hasPrevious) {
            const double length = (next - previous) * distance;
            const double alpha = 0.5 * (next + previous);
            double world[3];
            for (int axis = 0; axis < 3; ++axis) world[axis] = source.coordinate[axis] + alpha * direction[axis];
            int voxel[3];
            bool inside = length >= 1e-12;
            for (int axis = 0; axis < 3; ++axis) {
                double coordinate = 0.0;
                for (int component = 0; component < 3; ++component)
                    coordinate += grid.inverse[axis * 3 + component] * (world[component] - grid.origin[component]);
                coordinate /= grid.spacing[axis];
                voxel[axis] = static_cast<int>(round(coordinate));
                inside = inside && voxel[axis] >= 0 && voxel[axis] < grid.dimensions[axis];
            }
            if (inside) {
                const size_t index = static_cast<size_t>(voxel[0]) * grid.dimensions[1] + voxel[1] +
                    static_cast<size_t>(voxel[2]) * grid.dimensions[0] * grid.dimensions[1];
                const double contribution = length * density[index];
                midpointDepth = cumulative + 0.5 * contribution;
                cumulative += contribution;
            }
        }
        previous = next;
        hasPrevious = true;
    }
    output[ray] = midpointDepth;
}

// One thread's private scratch: grow-only device buffers, pinned host staging and a non-blocking
// stream. depths() is called concurrently by the parallel record build, so nothing is shared
// between threads after construction; the mutex-guarded slot map only hands out these objects.
struct Slot {
    Buffer<Point> deviceTargets;
    Buffer<double> deviceDepths;
    PinnedBuffer<Point> hostPoints;
    PinnedBuffer<double> hostDepths;
    cudaStream_t stream = nullptr;
    size_t accounted = 0;   // bytes already reported in Impl::bufferBytes
    Slot() { check(cudaStreamCreateWithFlags(&stream, cudaStreamNonBlocking)); }
    ~Slot() { if (stream) cudaStreamDestroy(stream); }
    size_t bytes() const {
        return (deviceTargets.capacity + hostPoints.capacity) * sizeof(Point) +
            (deviceDepths.capacity + hostDepths.capacity) * sizeof(double);
    }
};

} // namespace

struct CudaRayTracer::Impl {
    TraceGrid grid;
    int device = 0;
    Buffer<double> density;
    // Per-thread scratch slots, keyed by thread id and created lazily under slotsMutex. The map
    // is only touched for the lookup, never while a kernel runs, so concurrent traces do not
    // queue behind each other. The number of slots is bounded by the threads of one engine
    // build: the tracer is owned by a function-local PencilBeamEngine and dies with it at the
    // end of each pipeline stage, so worker threads persisting across parallel regions is not
    // the binding constraint.
    std::mutex slotsMutex;
    std::unordered_map<std::thread::id, std::unique_ptr<Slot>> slots;
    std::atomic<size_t> bufferBytes{0};   // summed grow-only capacity, never shrinks

    ~Impl() { cudaSetDevice(device); }

    Slot& slot() {
        std::lock_guard<std::mutex> guard(slotsMutex);
        auto found = slots.find(std::this_thread::get_id());
        if (found != slots.end()) return *found->second;
        auto inserted = slots.emplace(std::this_thread::get_id(), std::make_unique<Slot>());
        return *inserted.first->second;
    }
};

CudaRayTracer::CudaRayTracer(const Grid& grid, const double* density) : m_impl(std::make_unique<Impl>()) {
    check(cudaGetDevice(&m_impl->device));
    const auto dimensions = grid.getDimensions();
    const auto spacing = grid.getSpacing();
    const auto origin = grid.getOrigin();
    const auto row = grid.getRowDirection(), column = grid.getColumnDirection(), slice = grid.getSliceDirection();
    const Mat3 inverseDirection = inverse(Mat3(column[0], row[0], slice[0], column[1], row[1], slice[1],
        column[2], row[2], slice[2]));
    for (int axis = 0; axis < 3; ++axis) {
        m_impl->grid.dimensions[axis] = static_cast<int>(dimensions[axis]);
        m_impl->grid.spacing[axis] = spacing[axis];
        m_impl->grid.origin[axis] = origin[axis];
    }
    for (int component = 0; component < 3; ++component) {
        Vec3 unit{0.0, 0.0, 0.0};
        unit[component] = 1.0;
        const auto transformed = inverseDirection * unit;
        for (int axis = 0; axis < 3; ++axis) m_impl->grid.inverse[axis * 3 + component] = transformed[axis];
    }
    m_impl->density.reserve(grid.getNumVoxels());
    check(cudaMemcpy(m_impl->density.data, density, grid.getNumVoxels() * sizeof(double), cudaMemcpyHostToDevice));
}

CudaRayTracer::~CudaRayTracer() = default;

size_t CudaRayTracer::capacityBytes() const {
    return m_impl->bufferBytes.load(std::memory_order_relaxed);
}

std::vector<double> CudaRayTracer::depths(const Vec3& source, const std::vector<Vec3>& targets) {
    check(cudaSetDevice(m_impl->device));
    std::vector<double> result(targets.size());
    if (targets.empty()) return result;
    // The per-thread stream keeps this trace off the legacy default stream, which every thread
    // implicitly shares: work on the legacy stream cannot overlap with work on it, so concurrent
    // callers would serialise again even with private buffers. Non-blocking means it never syncs
    // with the legacy stream either. The copies below are async on this stream and the
    // cudaStreamSynchronize at the end returns exactly this kernel's results, so the output is
    // bitwise identical to the former synchronous default-stream version.
    Slot& scratch = m_impl->slot();
    const size_t count = targets.size();
    scratch.deviceTargets.reserve(count);
    scratch.deviceDepths.reserve(count);
    scratch.hostPoints.reserve(count);
    scratch.hostDepths.reserve(count);
    const size_t bytes = scratch.bytes();
    if (bytes > scratch.accounted) {
        m_impl->bufferBytes.fetch_add(bytes - scratch.accounted, std::memory_order_relaxed);
        scratch.accounted = bytes;
    }
    for (size_t index = 0; index < count; ++index)
        scratch.hostPoints.data[index] = Point{{targets[index][0], targets[index][1], targets[index][2]}};
    check(cudaMemcpyAsync(scratch.deviceTargets.data, scratch.hostPoints.data, count * sizeof(Point),
        cudaMemcpyHostToDevice, scratch.stream));
    const Point origin{{source[0], source[1], source[2]}};
    traceDepths<<<static_cast<unsigned>((count + 127) / 128), 128, 0, scratch.stream>>>(m_impl->grid, origin,
        scratch.deviceTargets.data, count, m_impl->density.data, scratch.deviceDepths.data);
    check(cudaGetLastError());
    check(cudaMemcpyAsync(scratch.hostDepths.data, scratch.deviceDepths.data, count * sizeof(double),
        cudaMemcpyDeviceToHost, scratch.stream));
    check(cudaStreamSynchronize(scratch.stream));
    std::copy_n(scratch.hostDepths.data, count, result.data());
    return result;
}

} // namespace optirad

#undef check
