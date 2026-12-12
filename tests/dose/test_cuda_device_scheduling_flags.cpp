#include <gtest/gtest.h>

#include "dose/CudaDeviceScheduling.hpp"

#include <cuda.h>
#include <cuda_runtime.h>

#include <atomic>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

// Regression for the schedule-field masking in CudaDeviceScheduling.cu.
//
// CU_CTX_SCHED_* is a mutually exclusive 3-bit ENUM (AUTO=0x0, SPIN=0x1, YIELD=0x2,
// BLOCKING_SYNC=0x4), not a bitmask. cuDevicePrimaryCtxSetFlags() replaces the whole flag word, so
// the implementation must carry the *other* bits over (mapHost, syncMemOps) while *replacing* the
// schedule field. OR-ing 0x4 onto a pre-existing SPIN or YIELD asks the driver for 0x5/0x6, which it
// rejects with CUDA_ERROR_INVALID_VALUE; the driver route then fails and the code drops to the
// cudaSetDeviceFlags fallback, which succeeds but creates the primary context early - losing exactly
// the laziness the driver route exists to buy.
//
// The pre-existing state must be seeded before the process's only apply, and the apply is
// one-shot, so each mode needs its own process: CTest registers this binary three times with
// OPTIRAD_PREEXISTING_SCHED=yield, =spin, or =race. "race" leaves the flags pristine and instead
// exercises the process's FIRST call from eight threads at once — the main scheduling binary cannot
// do that, because its global environment already performs the apply before any test body runs.
namespace optirad::tests {
namespace {

constexpr unsigned int kScheduleMask = 0x7u;

std::string preexistingMode() {
    const char* env = getenv("OPTIRAD_PREEXISTING_SCHED");
    return env ? env : "";
}

// A parent application that chose SPIN or YIELD must not turn our own configuration into a failed
// driver call, nor into a primary context created early by the runtime fallback.
TEST(CudaDeviceSchedulingPreExistingFlags, ScheduleFieldIsReplacedNotOrEd) {
    const std::string mode = preexistingMode();
    if (mode != "spin" && mode != "yield")
        GTEST_SKIP() << "requires OPTIRAD_PREEXISTING_SCHED=spin or =yield (got '" << mode << "')";
    const unsigned int pre = mode == "spin" ? CU_CTX_SCHED_SPIN : CU_CTX_SCHED_YIELD;

    ASSERT_EQ(cuInit(0), CUDA_SUCCESS);
    ASSERT_EQ(cuDevicePrimaryCtxSetFlags(0, pre), CUDA_SUCCESS) << "cannot seed the pre-state";
    unsigned int state = 0;
    int active = -1;
    cuDevicePrimaryCtxGetState(0, &state, &active);
    ASSERT_EQ(state & kScheduleMask, pre)
        << "seeding failed (state 0x" << std::hex << state << " for 0x" << pre << std::dec
        << "), so this case would prove nothing";
    ASSERT_EQ(active, 0) << "the primary context already exists; the case is meaningless";

    testing::internal::CaptureStdout();
    const bool configured = configureCudaDeviceScheduling();
    const std::string log = testing::internal::GetCapturedStdout();
    unsigned int runtime = 0;
    cudaGetDeviceFlags(&runtime);
    cuDevicePrimaryCtxGetState(0, &state, &active);

    // The failure this guards against: the driver call rejected 0x5/0x6, the runtime fallback
    // created the context, and the "(not yet created)" audit trail is gone.
    EXPECT_EQ(active, 0) << "configuring created the primary context (pre-existing schedule " << mode
                         << "), i.e. the driver route failed and cudaSetDeviceFlags took over.\nlog: "
                         << log;
    EXPECT_TRUE(configured) << "blocking sync did not end up in effect (pre-existing schedule "
                            << mode << ").\nlog: " << log;
    EXPECT_EQ(state & kScheduleMask, CU_CTX_SCHED_BLOCKING_SYNC)
        << "primary context reports schedule 0x" << std::hex << (state & kScheduleMask) << std::dec
        << " after configuration (full state 0x" << std::hex << state << std::dec << ")";
    EXPECT_NE(runtime & cudaDeviceScheduleBlockingSyncBit, 0u)
        << "cudaGetDeviceFlags reports 0x" << std::hex << runtime << std::dec;
}

// The header promises thread safety on the path that actually matters: eight threads racing the
// process's FIRST call (no environment, no prior call) must agree on the answer and must produce
// exactly one apply log line. A guard that only latched on success, or a plain
// `if (!done) { done = true; apply(); }`, would log more than once or let threads disagree here.
TEST(CudaDeviceSchedulingPreExistingFlags, ConcurrentFirstCallsApplyOnce) {
    if (preexistingMode() != "race")
        GTEST_SKIP() << "requires OPTIRAD_PREEXISTING_SCHED=race (the process's first call must be "
                        "the racing one)";
    ASSERT_EQ(cuInit(0), CUDA_SUCCESS);
    unsigned int state = 0;
    int active = -1;
    cuDevicePrimaryCtxGetState(0, &state, &active);
    ASSERT_EQ(active, 0) << "the primary context already exists; the race is meaningless";

    testing::internal::CaptureStdout();
    std::vector<std::thread> workers;
    std::atomic<int> trues{0};
    for (int i = 0; i < 8; ++i) {
        workers.emplace_back([&trues] {
            if (configureCudaDeviceScheduling()) trues.fetch_add(1);
        });
    }
    for (auto& t : workers) t.join();
    const std::string log = testing::internal::GetCapturedStdout();
    cuDevicePrimaryCtxGetState(0, &state, &active);

    size_t applies = 0;
    for (size_t pos = log.find("CUDA scheduling: primary context"); pos != std::string::npos;
         pos = log.find("CUDA scheduling: primary context", pos + 1))
        ++applies;
    EXPECT_EQ(applies, 1u) << "the apply step ran " << applies << " times for 8 racing threads\n"
                           << log;
    EXPECT_EQ(trues.load(), 8) << "workers disagreed on whether blocking sync is in effect";
    EXPECT_EQ(state & kScheduleMask, CU_CTX_SCHED_BLOCKING_SYNC);
    EXPECT_EQ(active, 0) << "the apply created the primary context";
}

} // namespace
} // namespace optirad::tests
