#pragma once

namespace optirad {

/// Value of cudaDeviceScheduleBlockingSync, repeated here so that plain C++ translation units
/// (tests, future callers) can check it without pulling the CUDA headers into the C++ build.
constexpr unsigned int cudaDeviceScheduleBlockingSyncBit = 0x4u;

/// Puts the CUDA primary context of the current device in blocking-sync scheduling mode, so that
/// cudaStreamSynchronize/cudaDeviceSynchronize park the calling thread on a futex instead of
/// busy-polling the GPU. CudaRayTracer::depths() syncs once per beam from each OpenMP worker, so
/// with the default cudaDeviceScheduleAuto (which spins whenever CUDA contexts <= logical CPUs)
/// eight workers burned 662% CPU (957 s of user time against 150 s of wall) while the device was
/// the bottleneck and starved the serial CPU phases of the same run.
///
/// Thread-safe, and idempotent in the normal case: once blocking sync is confirmed in effect, later
/// calls are a single atomic load. A FAILED attempt is not latched - the dose funnels call this
/// again per model build, so a transient driver failure gets retried (bounded) instead of stranding
/// the process in spin mode forever. It works at any point of the process (the driver call also
/// applies to an already-created primary context), but calling it before the first CUDA call is what
/// avoids creating that context early - see the .cu file for why the driver API is used. The
/// application entry points call it in main(); the CUDA dose funnels in PencilBeamEngine and
/// FluenceDoseModel::enableCuda call it again as a safety net so no entry point can reach the
/// device unconfigured.
///
/// Only the current device is configured; OptiRad never enumerates devices, so that is device 0.
///
/// Returns true when blocking sync is in effect. In a build without OPTIRAD_ENABLE_CUDA it is a
/// no-op that returns false.
bool configureCudaDeviceScheduling();

/// Scheduling flags currently in effect for the current device (cudaGetDeviceFlags), or 0 when
/// CUDA is unavailable or the query failed. Test bit cudaDeviceScheduleBlockingSyncBit on the
/// result to confirm the mode actually took. Does not create the context.
unsigned int cudaDeviceScheduleFlags();

} // namespace optirad
