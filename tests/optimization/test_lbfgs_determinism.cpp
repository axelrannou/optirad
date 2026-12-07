/**
 * M8: the L-BFGS parallel summations must be bit-reproducible — identical across repeated runs
 * and across OpenMP thread counts. Regression guard for the deterministic reductions (dot and
 * the L1/L2 regularization sums) that removed the last run-to-run jitter of the optimizer.
 */
#include <gtest/gtest.h>

#include "optimization/optimizers/LBFGSOptimizer.hpp"
#include "optimization/objectives/NormalTissueObjective.hpp"
#include "optimization/objectives/SquaredDeviation.hpp"
#include "optimization/objectives/SquaredOverdose.hpp"
#include "dose/IDoseOperator.hpp"
#include "../DenseDoseOperator.hpp"
#include "geometry/Structure.hpp"
#include "geometry/StructureSet.hpp"
#include "geometry/Grid.hpp"
#include "utils/DeterministicSum.hpp"
#include "utils/Logger.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <memory>
#include <random>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace optirad::tests {

namespace {

/// Exact bit pattern of a double, for bit-identity assertions (not EXPECT_DOUBLE_EQ).
inline std::uint64_t bitsOf(double v) {
    std::uint64_t u = 0;
    std::memcpy(&u, &v, sizeof(u));
    return u;
}

#ifdef _OPENMP
void setThreads(int n) { omp_set_num_threads(n); }
#else
void setThreads(int) {}
#endif

} // namespace

// (a) detDot / deterministicSum: bit-identical across thread counts on a large vector with
// adversarial magnitudes (mixed exponents, where the summation order changes the last bits).
TEST(LbfgsDeterminism, DotIsBitIdenticalAcrossThreadCounts) {
    const long long n = 40000;  // > 16 blocks of 1024: exercises the block-merge path
    std::vector<double> a(static_cast<size_t>(n)), b(static_cast<size_t>(n));
    std::mt19937_64 rng(12345);
    for (long long i = 0; i < n; ++i) {
        // Spread the exponents over ~30 decades so associativity errors are visible in the
        // last bits, and make most products non-trivially signed.
        const double ea = std::ldexp(static_cast<double>((rng() % 2000) + 1) / 2000.0,
                                     static_cast<int>(rng() % 60) - 30);
        const double eb = std::ldexp(static_cast<double>((rng() % 2000) + 1) / 2000.0,
                                     static_cast<int>(rng() % 60) - 30);
        a[static_cast<size_t>(i)] = (rng() & 1) ? ea : -ea;
        b[static_cast<size_t>(i)] = (rng() & 1) ? eb : -eb;
    }

    const std::uint64_t expected = bitsOf(detDot(a.data(), b.data(), n));
    for (int threads : {1, 2, 4, 8}) {
        setThreads(threads);
        // Repeated calls at the same thread count must also be stable.
        EXPECT_EQ(bitsOf(detDot(a.data(), b.data(), n)), expected) << "threads=" << threads;
        EXPECT_EQ(bitsOf(detDot(a.data(), b.data(), n)), expected) << "threads=" << threads;
    }
    setThreads(1);

    // The generic sum form must agree with the dot wrapper bit for bit.
    const double viaSum = deterministicSum(n, [&](long long i) { return a[i] * b[i]; });
    EXPECT_EQ(bitsOf(viaSum), expected);

    // Sanity: the value is finite and the block count depends only on the length.
    EXPECT_TRUE(std::isfinite(viaSum));
    EXPECT_EQ(deterministicReductionBlocks(0), 1);
    EXPECT_EQ(deterministicReductionBlocks(1024), 1);
    EXPECT_EQ(deterministicReductionBlocks(1025), 2);
    EXPECT_EQ(deterministicReductionBlocks(1000000000LL), 16);
}

// Block-count boundaries and partition integrity: every index must be counted exactly once, at
// every count around the 1024-term block threshold and the 16-block cap, whatever the threads.
TEST(LbfgsDeterminism, SumPartitionsEveryIndexExactlyOnceAtAllBoundaries) {
    // term(i) = i + 1 are exactly representable integers, so the double sum is exact for these
    // sizes: any gap, overlap or off-by-one in the block split shows up as a wrong value.
    const long long counts[] = {-5, 0, 1, 2, 1023, 1024, 1025, 2047, 2048, 2049,
                                16383, 16384, 16385, 40000};
    for (long long n : counts) {
        const double expected = n > 0 ? static_cast<double>(n) * static_cast<double>(n + 1) / 2.0
                                      : 0.0;
        for (int threads : {1, 2, 3, 8}) {
            setThreads(threads);
            const double s = deterministicSum(n, [](long long i) {
                return static_cast<double>(i) + 1.0;
            });
            EXPECT_DOUBLE_EQ(s, expected) << "count=" << n << " threads=" << threads;
        }
    }
    setThreads(1);
}

// Exact-coverage probe at the 16-block cap boundary and large N: sum of 1.0 must equal the
// count exactly (every index counted once, none twice), including counts where the cap forces
// more than 1024 terms per block. Also: empty dot is 0.0 and blocks() saturates at 16.
TEST(LbfgsDeterminism, OnesCoverageAtCapBoundaryAndLargeN) {
    const long long counts[] = {0, 1, 1024, 1025, 16384, 16385, 32768, 32769, 1048576, 1048577};
    for (long long n : counts) {
        for (int threads : {1, 2, 8}) {
            setThreads(threads);
            const double s = deterministicSum(n, [](long long) { return 1.0; });
            EXPECT_EQ(s, static_cast<double>(n)) << "count=" << n << " threads=" << threads;
        }
    }
    setThreads(1);

    EXPECT_EQ(deterministicReductionBlocks(32768), 16);
    EXPECT_EQ(deterministicReductionBlocks(16384), 16);

    // Empty dot product is exactly zero and touches no memory.
    EXPECT_EQ(detDot(nullptr, nullptr, 0), 0.0);
}

// The helper must not change the answer, only its reproducibility: on a well-conditioned vector
// the block-order sum matches a plain sequential accumulation to within float accumulation error.
TEST(LbfgsDeterminism, SumAgreesWithSequentialAccumulationWithinTolerance) {
    const long long n = 50000;
    std::vector<double> v(static_cast<size_t>(n));
    std::mt19937_64 rng(999);
    double sequential = 0.0;
    for (long long i = 0; i < n; ++i) {
        v[static_cast<size_t>(i)] =
            static_cast<double>((rng() % 2000) + 1) / 1000.0;  // ~[0.001, 2.0], all positive
        sequential += v[static_cast<size_t>(i)];
    }
    const double block = deterministicSum(n, [&](long long i) { return v[i]; });
    EXPECT_NEAR(block, sequential, 1e-9 * std::abs(sequential));
}

// NormalTissueObjective::compute went through the same conversion; guard it at a length that
// exercises the block-merge path (> 16 blocks), including out-of-range voxel indices.
TEST(LbfgsDeterminism, NormalTissueObjectiveIsBitIdenticalAcrossThreadCounts) {
    const size_t nvox = 5000;  // > 16 blocks of 1024
    std::vector<size_t> voxels(nvox);
    std::vector<double> limits(nvox);
    for (size_t k = 0; k < nvox; ++k) {
        voxels[k] = k;
        limits[k] = 20.0 + static_cast<double>(k % 37);
    }
    voxels[nvox - 1] = 10ULL * nvox;  // out-of-range index: contributes nothing

    std::vector<double> dose(nvox);
    std::mt19937_64 rng(7);
    for (size_t k = 0; k < nvox; ++k) {
        // Mix below/above the limit so the max(0, excess)^2 branch is exercised both ways.
        dose[k] = static_cast<double>(rng() % 10000) / 100.0;
    }

    NormalTissueObjective nto(voxels, limits);
    nto.setWeight(3.5);

    const std::uint64_t expected = bitsOf(nto.compute(dose));
    for (int threads : {1, 2, 4, 8}) {
        setThreads(threads);
        EXPECT_EQ(bitsOf(nto.compute(dose)), expected) << "threads=" << threads;
    }
    setThreads(1);

    // And the value is the weighted mean of the clipped squared excesses.
    double ref = 0.0;
    for (size_t k = 0; k < nvox; ++k) {
        if (voxels[k] >= dose.size()) continue;
        const double e = dose[voxels[k]] - limits[k];
        if (e > 0.0) ref += e * e;
    }
    EXPECT_NEAR(nto.compute(dose), 3.5 * ref / static_cast<double>(nvox),
                1e-10 * std::abs(3.5 * ref / static_cast<double>(nvox)));
}

namespace {

// Small synthetic fluence problem (the same shape as test_lbfgs_optimizer) with L1/L2
// regularization enabled so the deterministic regularization sums are on the path.
struct Fixture {
    Grid grid;
    StructureSet structures;
    DenseDoseOperator op;
    std::unique_ptr<SquaredDeviation> targetObj;
    std::unique_ptr<SquaredOverdose> oarObj;
    std::vector<ObjectiveFunction*> objectives;

    Fixture()
        : grid(makeGrid()), structures(makeStructures(grid)), op(makeVoxels(grid), 200) {
        fillOperator();
        targetObj = std::make_unique<SquaredDeviation>();
        targetObj->setStructure(structures.getStructureByName("PTV"));
        targetObj->setWeight(100.0);
        targetObj->setPrescribedDose(60.0);
        oarObj = std::make_unique<SquaredOverdose>();
        oarObj->setStructure(structures.getStructureByName("OAR"));
        oarObj->setWeight(50.0);
        oarObj->setMaxDose(20.0);
        objectives.push_back(targetObj.get());
        objectives.push_back(oarObj.get());
    }

    double run() {
        LBFGSOptimizer optimizer;
        optimizer.setMaxIterations(40);
        optimizer.setMemorySize(6);
        optimizer.setVerbose(false);
        optimizer.setL2Regularization(1e-4);
        optimizer.setL1Regularization(1e-5);
        const OptimizationResult r = optimizer.optimize(op, objectives, {});
        return r.finalObjective;
    }

private:
    static Grid makeGrid() {
        Grid g;
        g.setDimensions(5, 5, 4);
        g.setSpacing(1.0, 1.0, 1.0);
        g.setOrigin({0.0, 0.0, 0.0});
        return g;
    }
    static size_t makeVoxels(const Grid& g) { return g.getNumVoxels(); }
    static StructureSet makeStructures(const Grid& g) {
        StructureSet set;
        std::vector<size_t> target;
        for (int k = 1; k < 4; ++k)
            for (int j = 1; j < 5; ++j)
                for (int i = 1; i < 5; ++i)
                    target.push_back(static_cast<size_t>(i + g.getDimensions()[0] * (j + g.getDimensions()[1] * k)));
        auto ptv = std::make_unique<Structure>();
        ptv->setName("PTV");
        ptv->setType("TARGET");
        ptv->setVoxelIndices(target);
        set.addStructure(std::move(ptv));
        std::vector<size_t> oar;
        for (size_t v = 0; v < g.getNumVoxels(); ++v)
            if (v % 7 == 0) oar.push_back(v);
        auto o = std::make_unique<Structure>();
        o->setName("OAR");
        o->setType("OAR");
        o->setVoxelIndices(oar);
        set.addStructure(std::move(o));
        return set;
    }
    void fillOperator() {
        std::mt19937_64 rng(42);
        for (size_t v = 0; v < op.getNumVoxels(); ++v)
            for (size_t b = 0; b < op.getNumBixels(); ++b)
                op.setValue(v, b, 0.01 + 0.1 * static_cast<double>(rng() % 1000) / 1000.0);
    }
};

} // namespace

// (b) End-to-end: repeated L-BFGS runs must produce the same final objective bits, at every
// thread count. Before M8 the OpenMP reductions in dot()/L1/L2 jittered the trajectory.
TEST(LbfgsDeterminism, EndToEndObjectiveIsBitIdenticalAcrossRunsAndThreads) {
    Logger::init();
    Fixture fx;

    setThreads(8);
    const std::uint64_t expected = bitsOf(fx.run());
    EXPECT_NE(expected, 0u);  // non-trivial objective actually computed

    for (int threads : {8, 4, 2, 1}) {
        setThreads(threads);
        EXPECT_EQ(bitsOf(fx.run()), expected) << "threads=" << threads;
    }
    setThreads(1);
}

} // namespace optirad::tests
