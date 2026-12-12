#include "CudaDeviceScheduling.hpp"

#include "utils/Logger.hpp"

#include <cuda.h>
#include <cuda_runtime.h>

#include <atomic>
#include <mutex>
#include <string>

// The plain-C++ header mirrors the CUDA constant for callers that must not see the CUDA headers.
// This pin only exists in CUDA-enabled builds (the stub .cpp has no CUDA headers to check against);
// in a CUDA-off build the mirror is pinned at run time by test_cuda_device_scheduling_stub.
static_assert(optirad::cudaDeviceScheduleBlockingSyncBit == cudaDeviceScheduleBlockingSync,
              "cudaDeviceScheduleBlockingSyncBit drifted from the CUDA header");

namespace optirad {
namespace {

// The flag is applied at most once per process in the normal case: the primary-context flags are
// global state, and repeating the driver call after it succeeded is pointless. It is NOT latched on
// failure, though - cudaSetDeviceFlags can fail transiently (a busy driver, a failed context
// creation) and the dose funnels call this again per model build, so one failed attempt must not
// strand the process in spin mode for its whole life. kMaxAttempts bounds the retry loop so a
// permanently broken driver logs a handful of lines instead of one per beam.
constexpr int kMaxAttempts = 4;
std::mutex s_applyMutex;
std::atomic<int> s_attempts{0};
std::atomic<bool> s_blockingSync{false};

// Human-readable form of a CUDA context scheduling mask, for the startup log line: the schedule
// mode by name, any other set bits by name too (CU_CTX_MAP_HOST is implicit for the runtime API
// and would otherwise read as an unexplained 0x8), and the raw value.
std::string describeFlags(unsigned int flags) {
    const unsigned int schedule = flags & 0x7u;
    const char* name = schedule == CU_CTX_SCHED_AUTO ? "cudaDeviceScheduleAuto" :
        schedule == CU_CTX_SCHED_SPIN ? "cudaDeviceScheduleSpin" :
        schedule == CU_CTX_SCHED_YIELD ? "cudaDeviceScheduleYield" :
        schedule == CU_CTX_SCHED_BLOCKING_SYNC ? "cudaDeviceScheduleBlockingSync" : "unknown";
    std::string out = std::string(name) + " (0x" + [&] {
        static const char* hex = "0123456789abcdef";
        std::string s;
        for (int shift = 28; shift >= 0; shift -= 4) s += hex[(flags >> shift) & 0xf];
        while (s.size() > 1 && s.front() == '0') s.erase(s.begin());
        return s;
    }() + ")";
    if (flags & CU_CTX_MAP_HOST) out += " +mapHost";
    if (flags & CU_CTX_SYNC_MEMOPS) out += " +syncMemOps";
    return out;
}

bool applyBlockingSync() {
    // Driver API on purpose. cuDevicePrimaryCtxSetFlags() records the flags for a context that does
    // not exist yet and applies them when the runtime creates it, without creating the context
    // itself (verified: cuDevicePrimaryCtxGetState still reports active == 0 afterwards, and
    // cudaSetDeviceFlags called first *does* create it). It also still applies when the context is
    // already active, so a late call is not lost - but the early call keeps the context lazy.
    const CUresult init = cuInit(0);
    if (init != CUDA_SUCCESS) {
        Logger::warn("CUDA scheduling: cuInit failed (" + std::to_string(static_cast<int>(init)) +
            "), leaving the default device scheduling in place");
        return false;
    }

    // Only the current device is configured. OptiRad never enumerates devices and has no
    // --device option, so the runtime always uses device 0; a future multi-GPU path would have to
    // set this per device (cudaSetDevice + repeat) for the other traces to benefit.
    int device = 0;
    if (cudaGetDevice(&device) != cudaSuccess) device = 0;

    // cudaGetDeviceFlags is a pure observer (verified: it does not create the context), so the
    // value the runtime reports *before* the change is worth logging too - it is the 0x8 (implicit
    // mapHost, schedule Auto) that the 0xc below grew from.
    unsigned int runtimeBefore = 0;
    const bool reportedBefore = cudaGetDeviceFlags(&runtimeBefore) == cudaSuccess;

    unsigned int before = 0;
    int active = -1;
    const bool hadState = cuDevicePrimaryCtxGetState(device, &before, &active) == CUDA_SUCCESS;

    // SetFlags replaces the whole flag word, so the other bits (mapHost, syncMemOps) are carried
    // over - but the schedule field is a mutually exclusive 3-bit ENUM, not a mask: OR-ing
    // CU_CTX_SCHED_BLOCKING_SYNC onto a pre-existing SPIN (0x1) or YIELD (0x2) asks for 0x5/0x6,
    // which the driver rejects with CUDA_ERROR_INVALID_VALUE (verified). That would throw the
    // healthy path away and drop to the runtime fallback, which creates the context early - the
    // exact thing the driver route exists to avoid. So: clear the schedule field, then set it.
    const CUresult set =
        cuDevicePrimaryCtxSetFlags(device, (before & ~0x7u) | CU_CTX_SCHED_BLOCKING_SYNC);
    unsigned int after = 0;
    const bool hasState = cuDevicePrimaryCtxGetState(device, &after, &active) == CUDA_SUCCESS;

    // The primary-context state is what the runtime context inherits, but cudaGetDeviceFlags is the
    // value the running code actually sees, so check both and trust the second.
    unsigned int runtimeFlags = 0;
    const bool reported = cudaGetDeviceFlags(&runtimeFlags) == cudaSuccess;
    bool ok = set == CUDA_SUCCESS && reported &&
        (runtimeFlags & CU_CTX_SCHED_BLOCKING_SYNC) != 0u;

    Logger::info("CUDA scheduling: primary context of device " + std::to_string(device) +
        (active ? " (already active)" : " (not yet created)") + ": " +
        (hadState ? describeFlags(before) : std::string("state unavailable")) + " -> " +
        (hasState ? describeFlags(after) : std::string("state unavailable")) + ", runtime reports " +
        (reportedBefore ? describeFlags(runtimeBefore) : std::string("no flags")) + " -> " +
        (reported ? describeFlags(runtimeFlags) : std::string("no flags")) + " => " +
        (ok ? "blocking sync enabled" : "blocking sync NOT in effect"));

    if (!ok) {
        // Last resort: the runtime call. It can create the primary context to apply the flags, so
        // the "(not yet created)" laziness is lost on this path - that is the price of still
        // getting blocking sync, which matters more than the context being lazy.
        if (cudaSetDeviceFlags(cudaDeviceScheduleBlockingSync) == cudaSuccess &&
            cudaGetDeviceFlags(&runtimeFlags) == cudaSuccess &&
            (runtimeFlags & cudaDeviceScheduleBlockingSyncBit) != 0u) {
            ok = true;
            Logger::info("CUDA scheduling: cudaSetDeviceFlags fallback took effect, runtime reports " +
                describeFlags(runtimeFlags));
        } else {
            Logger::warn("CUDA scheduling: could not enable blocking sync; sync waits will spin and "
                "burn a full core each");
        }
    }
    return ok;
}

} // namespace

bool configureCudaDeviceScheduling() {
    // Success is sticky, failure is retried (up to kMaxAttempts) - see kMaxAttempts. The mutex is
    // held across the driver calls, which are microseconds and run once in the normal case; the
    // steady-state cost is one atomic load outside the lock.
    if (s_blockingSync.load(std::memory_order_acquire)) return true;
    std::lock_guard<std::mutex> lock(s_applyMutex);
    if (s_blockingSync.load(std::memory_order_relaxed)) return true;
    if (s_attempts.fetch_add(1) >= kMaxAttempts) return false;
    const bool ok = applyBlockingSync();
    s_blockingSync.store(ok, std::memory_order_release);
    return ok;
}

unsigned int cudaDeviceScheduleFlags() {
    unsigned int flags = 0;
    if (cudaGetDeviceFlags(&flags) != cudaSuccess) return 0;
    return flags;
}

} // namespace optirad
