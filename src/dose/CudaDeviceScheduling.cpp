// Sequential fallback for builds without OPTIRAD_ENABLE_CUDA: there is no device to schedule, so
// the entry points keep the same contract (no CUDA call is ever made) and the tests skip.
#include "CudaDeviceScheduling.hpp"

namespace optirad {

bool configureCudaDeviceScheduling() { return false; }

unsigned int cudaDeviceScheduleFlags() { return 0; }

} // namespace optirad
