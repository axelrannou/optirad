#pragma once

// Bit-reproducible floating-point aggregation helpers.
//
// OpenMP's reduction(+:...) combines partial sums in an order that depends on how the runtime
// distributes iterations, so parallel results vary run to run and with the thread count. These
// helpers fix the summation order to the data index alone: the interval [0, count) is split into
// a fixed number of contiguous blocks (a function of `count` only, never of the thread count),
// each block is owned by exactly one thread and accumulated in index order, and the block sums
// are merged in block order. Any thread count therefore produces the same bits, and repeated
// runs are bit-identical.

#include <algorithm>
#include <cstddef>

namespace optirad {

/// Minimum terms per block: below this the loop stays sequential (parallel overhead would
/// dominate). Changing either constant changes the summation tree and invalidates recorded bit
/// patterns (regression baselines pinned to deterministic values).
constexpr long long kTermsPerBlock = 1024;
/// Upper bound on the block count: caps the merge cost and the part[] buffer.
constexpr int kMaxBlocks = 16;

/// Number of blocks for a deterministic reduction: fixed for a given iteration count (never the
/// thread count), at least kTermsPerBlock terms per block so small loops stay sequential.
inline int deterministicReductionBlocks(long long count) {
    const long long nc = count > 0 ? count : 0;
    const long long blocks = (nc + kTermsPerBlock - 1) / kTermsPerBlock;
    return static_cast<int>(blocks < 1 ? 1 : (blocks > kMaxBlocks ? kMaxBlocks : blocks));
}

/// Sum term(0) + ... + term(count-1) in a thread-count-invariant order. `term(i)` must be
/// side-effect free w.r.t. the sum; it is called exactly once per index, in index order within
/// its block.
template <typename Term>
inline double deterministicSum(long long count, const Term& term) {
    if (count <= 0) return 0.0;
    const int blocks = deterministicReductionBlocks(count);
    const long long per = (count + blocks - 1) / blocks;
    double part[kMaxBlocks] = {0.0};
#pragma omp parallel for schedule(static)
    for (int b = 0; b < blocks; ++b) {
        const long long i0 = static_cast<long long>(b) * per;
        const long long i1 = std::min(i0 + per, count);
        double s = 0.0;
        for (long long i = i0; i < i1; ++i) s += term(i);
        part[b] = s;
    }
    double total = 0.0;
    for (int b = 0; b < blocks; ++b) total += part[b];
    return total;
}

/// Deterministic dot product: sum a[i]*b[i] in fixed block order (parallel across blocks).
inline double detDot(const double* a, const double* b, long long n) {
    return deterministicSum(n, [&](long long i) { return a[i] * b[i]; });
}

} // namespace optirad
