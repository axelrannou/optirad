#pragma once

#include "geometry/Grid.hpp"
#include <memory>
#include <vector>

namespace optirad {

/// GPU radiological-depth tracer. Thread-safe: depths() may be called concurrently from several
/// threads (the parallel fluence-model record build); each thread gets its own grow-only scratch
/// buffers and non-blocking stream, created lazily and held until the tracer is destroyed.
class CudaRayTracer {
public:
    CudaRayTracer(const Grid& grid, const double* density);
    ~CudaRayTracer();
    std::vector<double> depths(const Vec3& source, const std::vector<Vec3>& targets);
    /// Grow-only capacity (device + pinned host) of the per-thread scratch buffers, in bytes
    /// (the resident density grid is not counted). Never shrinks; available for memory reporting.
    size_t capacityBytes() const;
private:
    struct Impl;
    std::unique_ptr<Impl> m_impl;
};

} // namespace optirad