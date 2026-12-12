#include <gtest/gtest.h>

#include "dose/CudaDeviceScheduling.hpp"

// The non-CUDA branch of CudaDeviceScheduling is normally only compiled in the CI CUDA-OFF gate.
// This target compiles src/dose/CudaDeviceScheduling.cpp (the stub TU) directly into the test
// binary, so the stub contract - no device, no CUDA call, stable false/0 - is checked in every
// build, including CUDA-enabled developer builds like this one. It must not link optirad_dose:
// that would pull in the .cu implementation and collide with the stub symbols.
namespace optirad::tests {
namespace {

TEST(CudaDeviceSchedulingStub, ReportsNoDeviceWithoutCallingCuda) {
    EXPECT_FALSE(configureCudaDeviceScheduling());
    EXPECT_FALSE(configureCudaDeviceScheduling()) << "the stub must be stable across calls";
    EXPECT_EQ(cudaDeviceScheduleFlags(), 0u);
    EXPECT_EQ(cudaDeviceScheduleBlockingSyncBit, 0x4u);
}

} // namespace
} // namespace optirad::tests
