#include <gtest/gtest.h>

#include "dose/FluenceDoseModel.hpp"

#include <array>
#include <cmath>
#include <cstring>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

// The CUDA gather CSR (the voxel-order record sort + upload + adjoint CSR build) runs in a single
// OpenMP region over beams in CudaFluenceBackend's constructor. permuteByVoxel is a stable
// per-beam counting sort and per-beam order is preserved, so the record bytes — and therefore the
// gather's dose bits — must be bitwise identical to a serial build at any thread count. These
// tests are the acceptance check for that: they build the same model under 1/2/4/8 threads and
// require recordHash() and the full dose grid to match byte for byte.
namespace optirad::tests {
namespace {

#ifdef OPTIRAD_HAS_CUDA

// A deterministic multi-beam model big enough to exercise the parallel region (each beam spans
// every voxel with distinct depth/pixel values), yet small enough to build in milliseconds.
FluenceDoseModel makeModel() {
    const size_t voxels = 64, side = 8;   // 8x8 image, 64 pixels
    FluenceDoseModel model(voxels, side, 1.0, 1.0);
    std::array<std::vector<double>, 3> kernel;
    for (size_t component = 0; component < 3; ++component) {
        kernel[component].resize(9);
        for (size_t index = 0; index < 9; ++index)
            kernel[component][index] = (index + 1.0) * (component + 1.0) / 31.0;
    }
    model.addKernel(0, kernel, 3);
    model.addKernel(1, kernel, 3);
    // 12 beams: enough to spread across 8 threads and hit the dynamic schedule.
    for (size_t beam = 0; beam < 12; ++beam) {
        std::vector<FluenceDoseModel::VoxelRecord> records;
        for (uint32_t voxel = 0; voxel < voxels; ++voxel) {
            // Deliberately unsorted by voxel within a beam so the stable sort has real work; ties
            // (repeated voxels) preserve build order, which is what the gather relies on.
            const uint32_t key = (voxel * 7u + beam * 3u) % static_cast<uint32_t>(voxels);
            records.push_back({key,
                0.25f + 0.1f * static_cast<float>(voxel),
                6.75f - 0.1f * static_cast<float>(voxel),
                {0.7f + 0.01f * beam, 0.2f, 0.1f + 0.02f * voxel}});
        }
        model.addBeam(beam % 2, records);
    }
    return model;
}

std::vector<std::vector<float>> makeFluence(const FluenceDoseModel& model) {
    const size_t pixels = model.imagePixels();
    std::vector<std::vector<float>> images(model.numBeams(), std::vector<float>(pixels));
    for (size_t beam = 0; beam < images.size(); ++beam)
        for (size_t pixel = 0; pixel < pixels; ++pixel)
            images[beam][pixel] = static_cast<float>(std::sin(0.17 * pixel + beam));
    return images;
}

// Fingerprints a dose grid bitwise (exact double bits, not a tolerance).
std::string doseFingerprint(const std::vector<double>& dose) {
    std::string out;
    out.reserve(dose.size() * sizeof(double));
    out.append(reinterpret_cast<const char*>(dose.data()), dose.size() * sizeof(double));
    return out;
}

// Fingerprints a fluence-gradient image set bitwise (exact float bits, not a tolerance). The
// adjoint CSR is the only thing that feeds computeGradient, so this is the assertion that actually
// locks in the thread-safety of buildScatterCsr's shared state.
std::string gradientFingerprint(const std::vector<std::vector<float>>& gradient) {
    std::string out;
    for (const auto& plane : gradient)
        out.append(reinterpret_cast<const char*>(plane.data()), plane.size() * sizeof(float));
    return out;
}

std::vector<double> makeVoxelGradient(const FluenceDoseModel& model) {
    std::vector<double> gradient(model.numVoxels());
    for (size_t voxel = 0; voxel < gradient.size(); ++voxel)
        gradient[voxel] = std::cos(0.31 * voxel) + 0.5 * std::sin(0.07 * voxel);
    return gradient;
}

void setThreads(int n) {
#ifdef _OPENMP
    omp_set_num_threads(n);
#else
    (void)n;
#endif
}

// The load-bearing test: the parallel gather-CSR build must produce a recordHash() and a dose grid
// bitwise identical to the serial build, at 1/2/4/8 threads.
TEST(CudaGatherCsrBuild, BitwiseIdenticalAcrossThreadCounts) {
    const auto reference = makeModel();
    const auto images = makeFluence(reference);
    const auto voxelGradient = makeVoxelGradient(reference);

    // Serial CUDA build is the reference for both the record fingerprint and the dose bits.
    setThreads(1);
    auto serial = makeModel();
    serial.enableCuda(0, /*forwardOnly*/ false);
    ASSERT_TRUE(serial.usesCuda());
    const uint64_t serialHash = serial.recordHash();
    const std::string serialDose = doseFingerprint(serial.computeDose(images));
    ASSERT_FALSE(serialDose.empty());
    const std::string serialGradient = gradientFingerprint(serial.computeGradient(voxelGradient));
    ASSERT_FALSE(serialGradient.empty());
    const size_t serialBytes = serial.cudaMemoryBytes();

    for (int threads : {2, 4, 8}) {
        setThreads(threads);
        auto parallel = makeModel();
        parallel.enableCuda(0, /*forwardOnly*/ false);
        ASSERT_TRUE(parallel.usesCuda());
        EXPECT_EQ(serialHash, parallel.recordHash())
            << "recordHash drifted at " << threads << " threads";
        EXPECT_EQ(serialDose, doseFingerprint(parallel.computeDose(images)))
            << "dose grid drifted at " << threads << " threads";
        // The adjoint path is what buildScatterCsr's shared state feeds; a race there would show up
        // here and nowhere else.
        EXPECT_EQ(serialGradient, gradientFingerprint(parallel.computeGradient(voxelGradient)))
            << "adjoint gradient drifted at " << threads << " threads";
        // buildScatterCsr charges device bytes atomically and the constructor folds them in; a lost
        // update would silently shrink createBixelLayout's remaining budget.
        EXPECT_EQ(serialBytes, parallel.cudaMemoryBytes())
            << "CUDA byte accounting drifted at " << threads << " threads";
    }
    setThreads(1);
}

// Forward-only streamed mode reassigns model.m_beams[i].records from inside the parallel region
// (sharing the voxel-ordered copy with the model). Per-element writes to distinct shared_ptr slots
// must be race-free and leave the gather bitwise identical to the serial build.
TEST(CudaGatherCsrBuild, ForwardOnlyStreamedBitwiseIdenticalAcrossThreadCounts) {
    const auto reference = makeModel();
    const auto images = makeFluence(reference);

    // Force the streamed path: a resident forward-only model reports fixed structures + all records
    // in cudaMemoryBytes(); shrink the budget so only the largest beam's records fit, which flips
    // residency off while still passing the constructor's "must hold maxRecords" gate.
    setThreads(1);
    auto probe = makeModel();
    probe.enableCuda(0, /*forwardOnly*/ true);
    const size_t recordBytes = sizeof(FluenceDoseModel::VoxelRecord);
    const size_t totalRecords = reference.numBeams() * reference.numVoxels();
    const size_t maxRecords = reference.numVoxels();
    ASSERT_GT(probe.cudaMemoryBytes(), totalRecords * recordBytes);
    const size_t streamedBudget =
        probe.cudaMemoryBytes() - (totalRecords - maxRecords) * recordBytes + 64;

    auto buildStreamed = [&](int threads) {
        setThreads(threads);
        auto model = makeModel();
        model.enableCuda(streamedBudget, /*forwardOnly*/ true);
        return model;
    };

    auto serial = buildStreamed(1);
    ASSERT_FALSE(serial.cudaGeometryResident()) << "fixture failed to force the streamed path";
    const uint64_t serialHash = serial.recordHash();
    const std::string serialDose = doseFingerprint(serial.computeDose(images));

    for (int threads : {2, 4, 8}) {
        auto parallel = buildStreamed(threads);
        ASSERT_FALSE(parallel.cudaGeometryResident());
        EXPECT_EQ(serialHash, parallel.recordHash())
            << "forward-only streamed recordHash drifted at " << threads << " threads";
        EXPECT_EQ(serialDose, doseFingerprint(parallel.computeDose(images)))
            << "forward-only streamed dose drifted at " << threads << " threads";
    }
    setThreads(1);
}

// The out-of-range voxel guard must still throw std::invalid_argument with the exact message from
// inside the parallel region (captured and rethrown serially), not abort the process.
TEST(CudaGatherCsrBuild, OutOfRangeRecordThrowsWithSameMessage) {
    FluenceDoseModel model(4, 8, 1.0, 1.0);
    std::array<std::vector<double>, 3> kernel;
    for (auto& table : kernel) table = std::vector<double>(9, 0.5);
    model.addKernel(0, kernel, 3);
    // Several valid beams plus one carrying a record whose voxel id is outside [0, numVoxels), so
    // the guard fires while other threads are mid-sort in the same region.
    const std::vector<FluenceDoseModel::VoxelRecord> good{
        {0u, 1.0f, 2.0f, {0.5f, 0.5f, 0.5f}}, {1u, 1.5f, 2.5f, {0.4f, 0.3f, 0.2f}}};
    model.addBeam(0, good);
    model.addBeam(0, good);
    model.addBeam(0, std::vector<FluenceDoseModel::VoxelRecord>{
        {99u, 1.0f, 2.0f, {0.5f, 0.5f, 0.5f}}});
    model.addBeam(0, good);
    model.addBeam(0, good);

    setThreads(4);
    try {
        model.enableCuda(0, false);
        FAIL() << "expected std::invalid_argument for an out-of-range voxel record";
    } catch (const std::invalid_argument& e) {
        EXPECT_STREQ("CUDA: dose record references a voxel outside the model", e.what());
    }
    setThreads(1);
}

#else  // !OPTIRAD_HAS_CUDA

// Match the house convention: the suite still exists (and is registered with CTest) in CUDA-less
// builds, it just skips.
TEST(CudaGatherCsrBuild, BitwiseIdenticalAcrossThreadCounts) {
    GTEST_SKIP() << "CUDA backend not compiled (the matrix-free model requires CUDA)";
}
TEST(CudaGatherCsrBuild, ForwardOnlyStreamedBitwiseIdenticalAcrossThreadCounts) {
    GTEST_SKIP() << "CUDA backend not compiled (the matrix-free model requires CUDA)";
}
TEST(CudaGatherCsrBuild, OutOfRangeRecordThrowsWithSameMessage) {
    GTEST_SKIP() << "CUDA backend not compiled (the matrix-free model requires CUDA)";
}

#endif // OPTIRAD_HAS_CUDA

} // namespace
} // namespace optirad::tests
