#include <gtest/gtest.h>

#include "dose/CudaDeviceScheduling.hpp"

#include <atomic>
#include <fstream>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#ifdef OPTIRAD_HAS_CUDA
#include "dose/FluenceDoseModel.hpp"
#include <cuda.h>
#include <array>
#endif

// CudaRayTracer::depths() blocks once per beam on its own stream from every OpenMP worker. With
// CUDA's default cudaDeviceScheduleAuto the wait busy-polls, so eight workers burned 662% CPU and
// starved the serial phases of the same run. configureCudaDeviceScheduling() must actually flip the
// device into blocking-sync mode - and cudaDeviceScheduleFlags() is the proof, not the return code.
//
// The tests deliberately do not include the CUDA headers: cudaDeviceScheduleFlags() is the
// observable, and the blocking-sync bit is mirrored in the header for exactly that reason. (The
// mirror is pinned against the real CUDA constant by a static_assert in CudaDeviceScheduling.cu, so
// comparing it to 0x4 here would only restate the header.)
namespace optirad::tests {
namespace {

#ifdef OPTIRAD_HAS_CUDA

// A two-beam model small enough to build in milliseconds; enabling CUDA on it forces the primary
// context to exist, which is what the dose path does in a real run.
FluenceDoseModel makeTinyModel() {
    FluenceDoseModel model(8, 4, 1.0, 1.0);   // 8 voxels, 4x4 image
    std::array<std::vector<double>, 3> kernel;
    for (auto& table : kernel) table = std::vector<double>(9, 0.5);
    model.addKernel(0, kernel, 3);
    model.addKernel(1, kernel, 3);
    const std::vector<FluenceDoseModel::VoxelRecord> records{
        {0u, 1.0f, 2.0f, {0.5f, 0.5f, 0.5f}}, {1u, 1.5f, 2.5f, {0.4f, 0.3f, 0.2f}}};
    model.addBeam(0, records);
    model.addBeam(1, records);
    return model;
}

// The apply step logs one line (Logger writes to std::cout) and must run exactly once per process.
//
// Test order must not matter (GoogleTest shuffles and repeats), so the process's first call happens
// in a global environment - before any test body, and therefore before anything in this binary can
// have created the primary context. The observation the laziness test needs is recorded there once
// and read by the tests, instead of depending on which test body happened to trigger the apply.
struct ApplyObservation {
    unsigned int flagsBefore = 0;   // primary-context flags before the apply
    unsigned int flagsAfter = 0;    // ... and after
    int activeBefore = -1;          // was the primary context already created?
    int activeAfter = -1;
    bool configured = false;        // return value of the first call
    std::string log;                // what that call logged
    int logLines = 0;               // apply log lines seen anywhere in the process
    bool valid = false;             // false only in a CUDA-off build
};
inline ApplyObservation& observation() {
    static ApplyObservation obs;
    return obs;
}

inline size_t countMarkers(const std::string& text) {
    // Only the main-path line counts: the cudaSetDeviceFlags fallback logs a second line, and
    // counting it would make the exactly-once check machine-dependent.
    size_t hits = 0;
    for (size_t pos = text.find("CUDA scheduling: primary context"); pos != std::string::npos;
         pos = text.find("CUDA scheduling: primary context", pos + 1)) {
        ++hits;
    }
    return hits;
}

class CudaDeviceSchedulingEnvironment : public ::testing::Environment {
public:
    void SetUp() override {
        ApplyObservation& obs = observation();
        if (obs.valid) return;   // --gtest_repeat keeps one process; record the first pass only
        int active = 0;
        cuDevicePrimaryCtxGetState(0, &obs.flagsBefore, &active);
        obs.activeBefore = static_cast<int>(active);
        testing::internal::CaptureStdout();
        obs.configured = configureCudaDeviceScheduling();
        obs.log = testing::internal::GetCapturedStdout();
        obs.logLines = static_cast<int>(countMarkers(obs.log));
        cuDevicePrimaryCtxGetState(0, &obs.flagsAfter, &active);
        obs.activeAfter = static_cast<int>(active);
        obs.valid = true;
    }
};

const bool s_environmentRegistered = [] {
    ::testing::AddGlobalTestEnvironment(new CudaDeviceSchedulingEnvironment);
    return true;
}();

// Calls the configurator from a test body, counting any apply log it still produces (normally
// none: the environment already did the work, which is the point of the idempotence tests).
bool callAndCount() {
    ApplyObservation& obs = observation();
    testing::internal::CaptureStdout();
    const bool enabled = configureCudaDeviceScheduling();
    const std::string out = testing::internal::GetCapturedStdout();
    obs.logLines += static_cast<int>(countMarkers(out));
    if (countMarkers(out) > 0 && obs.log.empty()) obs.log = out;
    return enabled;
}

class CudaDeviceScheduling : public ::testing::Test {
protected:
    static void TearDownTestSuite() {
        // Exactly one apply for the whole process: the environment's. A second one means the
        // one-shot is broken and the flags are being rewritten under a running context.
        EXPECT_EQ(observation().logLines, 1)
            << "the apply step logged " << observation().logLines
            << " times across the process; it must run exactly once";
    }
};

// The header promises "thread-safe" and "idempotent": eight threads racing the call must agree on
// the answer and must not each re-apply the flags.
TEST_F(CudaDeviceScheduling, ConcurrentCallsAgreeAndApplyOnce) {
    (void)s_environmentRegistered;
    testing::internal::CaptureStdout();
    std::vector<std::thread> workers;
    std::atomic<int> trues{0};
    for (int i = 0; i < 8; ++i) {
        workers.emplace_back([&trues] {
            if (configureCudaDeviceScheduling()) trues.fetch_add(1);
        });
    }
    for (auto& t : workers) t.join();
    const std::string out = testing::internal::GetCapturedStdout();
    observation().logLines += static_cast<int>(countMarkers(out));

    EXPECT_EQ(trues.load(), 8) << "workers disagreed on whether blocking sync is in effect";
    EXPECT_EQ(countMarkers(out), 0u) << "the apply step ran again from a worker thread";
    EXPECT_NE(cudaDeviceScheduleFlags() & cudaDeviceScheduleBlockingSyncBit, 0u);
}

// The load-bearing assertion: the flag is not merely requested, cudaGetDeviceFlags reports it.
TEST_F(CudaDeviceScheduling, BlockingSyncTakesEffect) {
    EXPECT_TRUE(observation().configured) << "the first call reported blocking sync as NOT in effect";
    EXPECT_TRUE(callAndCount());
    const unsigned int flags = cudaDeviceScheduleFlags();
    EXPECT_NE(flags & cudaDeviceScheduleBlockingSyncBit, 0u)
        << "cudaGetDeviceFlags reports 0x" << std::hex << flags << std::dec
        << " - the sync waits would still spin";
}

// The driver-API route is the whole point of the implementation: cuDevicePrimaryCtxSetFlags must
// record the flags without creating the primary context, while cudaSetDeviceFlags would create it
// (both verified). The environment observed the context state on both sides of the process's only
// apply, so this holds in any test order and on every --gtest_repeat pass. If it ever fails,
// someone moved configuration after context creation or back to the runtime API and the audit
// trail - and the laziness the driver route buys - is gone.
TEST_F(CudaDeviceScheduling, ApplyDoesNotCreateThePrimaryContext) {
    const ApplyObservation& obs = observation();
    ASSERT_TRUE(obs.valid) << "the environment did not run";
    ASSERT_EQ(obs.activeBefore, 0) << "something created the primary context before any test ran";
    EXPECT_EQ(obs.activeAfter, 0)
        << "configuring scheduling created the primary context; the driver route must not:\n"
        << obs.log;
    EXPECT_NE(obs.flagsAfter & CU_CTX_SCHED_BLOCKING_SYNC, 0u)
        << "the primary context does not carry the blocking-sync flag:\n" << obs.log;
    EXPECT_EQ(obs.log.find("blocking sync NOT in effect"), std::string::npos)
        << "blocking sync was reported as NOT in effect:\n" << obs.log;
}

// Repeated calls must be pure no-ops: same answer, same flags, no second write of global state.
TEST_F(CudaDeviceScheduling, RepeatCallsAreIdempotent) {
    ASSERT_TRUE(callAndCount());
    const unsigned int expected = cudaDeviceScheduleFlags();
    ASSERT_NE(expected & cudaDeviceScheduleBlockingSyncBit, 0u);
    const int before = observation().logLines;
    for (int i = 0; i < 5; ++i) {
        EXPECT_TRUE(callAndCount());
        EXPECT_EQ(cudaDeviceScheduleFlags(), expected) << "call #" << i << " changed the flags";
    }
    EXPECT_EQ(observation().logLines, before) << "a repeat call re-applied the flags";
}

// The mode must survive the context actually being created by device work.
TEST_F(CudaDeviceScheduling, FlagSurvivesDeviceWork) {
    ASSERT_TRUE(callAndCount());
    const unsigned int before = cudaDeviceScheduleFlags();
    ASSERT_NE(before & cudaDeviceScheduleBlockingSyncBit, 0u);

    auto model = makeTinyModel();
    model.enableCuda(0, /*forwardOnly*/ false);
    ASSERT_TRUE(model.usesCuda());
    EXPECT_NE(model.recordHash(), 0u);

    EXPECT_EQ(cudaDeviceScheduleFlags() & cudaDeviceScheduleBlockingSyncBit,
              before & cudaDeviceScheduleBlockingSyncBit)
        << "creating the context dropped the scheduling flag";
    EXPECT_EQ(cudaDeviceScheduleFlags(), before);
}

#else  // !OPTIRAD_HAS_CUDA

// The stub path is exercised for real by test_cuda_device_scheduling_stub, which compiles
// src/dose/CudaDeviceScheduling.cpp directly into its own binary in every build; these cover the
// CUDA-OFF build of this binary, where the same TU arrives through optirad_dose.
TEST(CudaDeviceScheduling, StubReportsNoDevice) {
    EXPECT_FALSE(configureCudaDeviceScheduling())
        << "without CUDA there is no device to schedule; the stub must report false";
    EXPECT_FALSE(configureCudaDeviceScheduling()) << "the stub must be stable across calls";
    EXPECT_EQ(cudaDeviceScheduleFlags(), 0u);
}
TEST(CudaDeviceScheduling, FlagSurvivesDeviceWork) {
    GTEST_SKIP() << "CUDA backend not compiled (the matrix-free model requires CUDA)";
}
TEST(CudaDeviceScheduling, ApplyDoesNotCreateThePrimaryContext) {
    GTEST_SKIP() << "CUDA backend not compiled";
}

#endif // OPTIRAD_HAS_CUDA

namespace {

#ifdef OPTIRAD_SOURCE_DIR
// Reads a repo source file; fails the calling test when it cannot.
std::string readSource(const std::string& rel) {
    std::ifstream in(std::string(OPTIRAD_SOURCE_DIR) + "/" + rel);
    EXPECT_TRUE(static_cast<bool>(in)) << "cannot read " << rel;
    std::ostringstream buf;
    buf << in.rdbuf();
    return buf.str();
}

// Removes // line comments (respecting string and character literals) and /* */ blocks, so a
// commented-out call cannot satisfy the searches below. Verified: the naive substring version
// passed when the call was commented out.
std::string stripComments(const std::string& src) {
    std::string out;
    out.reserve(src.size());
    bool inString = false, inChar = false, inLine = false, inBlock = false;
    for (size_t i = 0; i < src.size(); ++i) {
        const char c = src[i];
        const char next = i + 1 < src.size() ? src[i + 1] : '\0';
        if (inLine) {
            if (c == '\n') { inLine = false; out += c; }
            continue;
        }
        if (inBlock) {
            if (c == '*' && next == '/') { inBlock = false; ++i; }
            continue;
        }
        if (inString || inChar) {
            out += c;
            if (c == '\\') { if (i + 1 < src.size()) out += src[++i]; }
            else if (c == '"' && inString) inString = false;
            else if (c == '\'' && inChar) inChar = false;
            continue;
        }
        if (c == '"') { inString = true; out += c; continue; }
        if (c == '\'') { inChar = true; out += c; continue; }
        if (c == '/' && next == '/') { inLine = true; ++i; continue; }
        if (c == '/' && next == '*') { inBlock = true; ++i; continue; }
        out += c;
    }
    return out;
}
#endif  // OPTIRAD_SOURCE_DIR

} // namespace

// Regression guard for the app wiring: the flags only matter if main() applies them before the
// first CUDA call, and a silently deleted call would leave every test above green (each test binary
// configures the device itself). Scanning the entry points is the cheap way to catch it.
TEST(CudaDeviceSchedulingWiring, AppEntryPointsApplyItAfterLoggerInit) {
#ifndef OPTIRAD_SOURCE_DIR
    GTEST_SKIP() << "OPTIRAD_SOURCE_DIR not defined; cannot locate the app sources";
#else
    for (const std::string& rel :
         {std::string("apps/optirad_cli/main.cpp"), std::string("apps/optirad_gui/main.cpp")}) {
        const std::string src = stripComments(readSource(rel));

        ASSERT_NE(src.find("dose/CudaDeviceScheduling.hpp"), std::string::npos)
            << rel << " does not include the header";
        const size_t loggerPos = src.find("Logger::init()");
        ASSERT_NE(loggerPos, std::string::npos) << rel << " lost its Logger::init() call";
        const size_t callPos = src.find("configureCudaDeviceScheduling()");
        ASSERT_NE(callPos, std::string::npos)
            << rel << " no longer calls configureCudaDeviceScheduling() - sync waits would spin "
               "and burn a core each";
        EXPECT_GT(callPos, loggerPos)
            << rel << " must configure scheduling after Logger::init() so the result is logged";
    }
#endif
}

// The library-side safety net: both CUDA funnels of the dose engine must configure scheduling at
// their top, so an entry point that forgot (a validation tool, a future front-end) still gets
// blocking sync before it reaches the device. Source scan, like the app test above: the point is to
// catch the call disappearing, not to re-run the physics.
TEST(CudaDeviceSchedulingWiring, DoseFunnelsConfigureBeforeDeviceWork) {
#ifndef OPTIRAD_SOURCE_DIR
    GTEST_SKIP() << "OPTIRAD_SOURCE_DIR not defined; cannot locate the engine source";
#else
    const std::string src = readSource("src/dose/engines/PencilBeamEngine.cpp");
    ASSERT_NE(src.find("\"../CudaDeviceScheduling.hpp\""), std::string::npos)
        << "PencilBeamEngine.cpp does not include the scheduling header";

    // Each funnel: the configure call must appear after the signature and before the first
    // statement that touches the device.
    struct Funnel { const char* signature; const char* deviceWork; };
    for (const Funnel& f : {Funnel{"FluenceDoseModel PencilBeamEngine::buildFluenceModel",
                                   "model.enableCuda("},
                            // Marker stops at the argument list's opening: initDoseCalc's parameters
                            // are the engine's own business, and the guard is about ordering.
                            Funnel{"DoseMatrix PencilBeamEngine::calculateDoseDirect",
                                   "initDoseCalc(plan"}}) {
        const size_t fn = src.find(f.signature);
        ASSERT_NE(fn, std::string::npos) << "signature not found: " << f.signature;
        const size_t work = src.find(f.deviceWork, fn);
        ASSERT_NE(work, std::string::npos) << f.signature << ": no " << f.deviceWork << " call";
        const size_t call = src.find("configureCudaDeviceScheduling()", fn);
        ASSERT_NE(call, std::string::npos)
            << f.signature << " does not configure device scheduling";
        EXPECT_LT(call, work) << f.signature << " configures scheduling after it already touched "
                                 "the device";
    }

    // enableCuda() is reachable on its own (test_cuda_gather_csr and any library consumer call it
    // without going through the engine), so it must configure too - before the backend constructor
    // that first touches the device.
    const std::string model = readSource("src/dose/FluenceDoseModel.cpp");
    ASSERT_NE(model.find("\"CudaDeviceScheduling.hpp\""), std::string::npos)
        << "FluenceDoseModel.cpp does not include the scheduling header";
    const size_t fn = model.find("void FluenceDoseModel::enableCuda");
    ASSERT_NE(fn, std::string::npos) << "enableCuda signature not found";
    const size_t work = model.find("std::make_shared<CudaFluenceBackend>", fn);
    ASSERT_NE(work, std::string::npos) << "enableCuda does not construct the CUDA backend";
    const size_t call = model.find("configureCudaDeviceScheduling()", fn);
    ASSERT_NE(call, std::string::npos)
        << "enableCuda does not configure device scheduling; a caller that reaches the model "
           "directly would run with spinning sync waits";
    EXPECT_LT(call, work)
        << "enableCuda configures scheduling after the backend already touched the device";
#endif
}

} // namespace
} // namespace optirad::tests
