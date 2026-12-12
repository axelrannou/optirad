add_library(optirad_dose
    DoseMatrix.cpp
    DoseEngineFactory.cpp
    SiddonRayTracer.cpp
    SSDCalculator.cpp
    RadDepthCalculator.cpp
    FluenceDoseModel.cpp
    FluenceDoseOperator.cpp
    engines/PencilBeamEngine.cpp
)

# Without CUDA there is no device to schedule; the same two entry points are served by a stub so
# callers (apps, tests) do not need an #ifdef.
if(NOT OPTIRAD_ENABLE_CUDA)
    target_sources(optirad_dose PRIVATE CudaDeviceScheduling.cpp)
endif()

target_include_directories(optirad_dose PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(optirad_dose PUBLIC optirad_geometry optirad_core)
target_compile_definitions(optirad_dose PRIVATE OPTIRAD_DATA_DIR="${OPTIRAD_DATA_DIR}")

option(OPTIRAD_ENABLE_CUDA "Build CUDA matrix-free forward and adjoint dose backend" OFF)
if(OPTIRAD_ENABLE_CUDA)
    if(CMAKE_VERSION VERSION_LESS 3.18)
        message(FATAL_ERROR "OPTIRAD_ENABLE_CUDA requires CMake 3.18 or newer")
    endif()
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    target_sources(optirad_dose PRIVATE CudaFluenceBackend.cu CudaRayTracer.cu CudaDirectDose.cu CudaDeviceScheduling.cu)
    # CUDA::cuda_driver: CudaDeviceScheduling sets the primary-context scheduling flags through the
    # driver API (cuInit/cuDevicePrimaryCtxSetFlags), which - unlike cudaSetDeviceFlags - applies
    # them without creating the context first.
    target_link_libraries(optirad_dose PRIVATE CUDA::cudart CUDA::cufft CUDA::cuda_driver)
    target_compile_definitions(optirad_dose PUBLIC OPTIRAD_HAS_CUDA)
    set_target_properties(optirad_dose PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
    if(NOT CMAKE_CUDA_ARCHITECTURES)
        set_property(TARGET optirad_dose PROPERTY CUDA_ARCHITECTURES 75)
    endif()
    set_source_files_properties(CudaFluenceBackend.cu PROPERTIES COMPILE_OPTIONS "--fmad=false")
    set_source_files_properties(CudaRayTracer.cu PROPERTIES COMPILE_OPTIONS "--fmad=false")
    set_source_files_properties(CudaDirectDose.cu PROPERTIES COMPILE_OPTIONS "--fmad=false")
endif()

# OpenMP for parallel dose computation (optional)
find_package(OpenMP QUIET)
if(OpenMP_CXX_FOUND)
    target_link_libraries(optirad_dose PRIVATE OpenMP::OpenMP_CXX)
    # CudaFluenceBackend's gather-CSR build is a host OpenMP region inside a .cu file. The imported
    # OpenMP target scopes its -fopenmp flag to the CXX language only, so nvcc never sees it and the
    # pragma would be silently ignored; pass it through -Xcompiler for that source (libgomp is
    # already on the link line via the target above). nvcc's host pass then defines _OPENMP itself,
    # which is what the code's <omp.h> guard keys on.
    if(OPTIRAD_ENABLE_CUDA)
        set_source_files_properties(CudaFluenceBackend.cu PROPERTIES
            COMPILE_OPTIONS "--fmad=false;-Xcompiler=-fopenmp")
    endif()
endif()
