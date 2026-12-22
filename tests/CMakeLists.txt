# Tests configuration
enable_testing()

# Find GoogleTest
find_package(GTest REQUIRED)

# ============================================================================
# LEGACY TESTS (Manual main() functions) - For reference/compatibility
# ============================================================================

# Integration test for L-BFGS optimizer
add_executable(test_lbfgs_optimizer
    optimization/test_lbfgs_optimizer.cpp
)
target_include_directories(test_lbfgs_optimizer PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_lbfgs_optimizer PRIVATE optirad_optimization)

# DICOM importer test
add_executable(test_dicom_importer
    io/test_dicom_importer.cpp
)
target_include_directories(test_dicom_importer PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_dicom_importer PRIVATE optirad_io)

# Machine loader test
add_executable(test_machine_loader
    io/test_machine_loader.cpp
)
target_include_directories(test_machine_loader PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_machine_loader PRIVATE optirad_io GTest::gtest)
target_compile_definitions(test_machine_loader PRIVATE OPTIRAD_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
add_test(NAME MachineLoaderTest COMMAND test_machine_loader)

# Enable OpenMP if available
find_package(OpenMP)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_lbfgs_optimizer PRIVATE OpenMP::OpenMP_CXX)
endif()

# ============================================================================
# UNIT TESTS (GoogleTest) - Core Module
# ============================================================================

add_executable(test_patient
    core/test_patient.cpp
)
target_include_directories(test_patient PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_patient PRIVATE optirad_core GTest::gtest GTest::gtest_main)
add_test(NAME PatientTest COMMAND test_patient)

add_executable(test_hu_to_ed
    core/test_hu_to_ed.cpp
)
target_include_directories(test_hu_to_ed PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_hu_to_ed PRIVATE optirad_core GTest::gtest GTest::gtest_main)
add_test(NAME HuToEdTest COMMAND test_hu_to_ed)

add_executable(test_plan_analysis core/test_plan_analysis.cpp)
target_include_directories(test_plan_analysis PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_plan_analysis PRIVATE optirad_workflow GTest::gtest_main)
add_test(NAME PlanAnalysisTest COMMAND test_plan_analysis)

add_executable(test_plan_quality core/test_plan_quality.cpp)
target_include_directories(test_plan_quality PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_plan_quality PRIVATE optirad_workflow GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_plan_quality PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME PlanQualityIndicesTest COMMAND test_plan_quality)

add_executable(test_imported_plan_converter core/test_imported_plan_converter.cpp)
target_link_libraries(test_imported_plan_converter PRIVATE optirad_workflow GTest::gtest_main)
add_test(NAME ImportedPlanConverterTest COMMAND test_imported_plan_converter)

add_executable(test_plan
    core/test_plan.cpp
)
target_include_directories(test_plan PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_plan PRIVATE optirad_core GTest::gtest GTest::gtest_main)
add_test(NAME PlanTest COMMAND test_plan)

add_executable(test_beam
    core/test_beam.cpp
)
target_include_directories(test_beam PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_beam PRIVATE optirad_core GTest::gtest GTest::gtest_main)
add_test(NAME BeamTest COMMAND test_beam)

# Ray test
add_executable(test_ray
    core/test_ray.cpp
)
target_include_directories(test_ray PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_ray PRIVATE optirad_core GTest::gtest GTest::gtest_main)
add_test(NAME RayTest COMMAND test_ray)

# ============================================================================
# UNIT TESTS (GoogleTest) - Steering Module
# ============================================================================

add_executable(test_photon_imrt_stf_generator
    steering/test_photon_imrt_stf_generator.cpp
)
target_include_directories(test_photon_imrt_stf_generator PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_photon_imrt_stf_generator PRIVATE optirad_io optirad_core optirad_geometry GTest::gtest GTest::gtest_main)
target_compile_definitions(test_photon_imrt_stf_generator PRIVATE OPTIRAD_DATA_DIR="${OPTIRAD_DATA_DIR}")
add_test(NAME PhotonIMRTStfGeneratorTest COMMAND test_photon_imrt_stf_generator)

# OpenMP so the parallel dilation path (the one used in production) is compiled into this
# translation unit, which includes the header-only generator and therefore VoxelDilation.hpp.
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_photon_imrt_stf_generator PRIVATE OpenMP::OpenMP_CXX)
endif()

# ============================================================================
# UNIT TESTS (GoogleTest) - Geometry Module
# ============================================================================

add_executable(test_grid
    geometry/test_grid.cpp
)
target_include_directories(test_grid PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_grid PRIVATE optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME GridTest COMMAND test_grid)

add_executable(test_volume
    geometry/test_volume.cpp
)
target_include_directories(test_volume PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_volume PRIVATE optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME VolumeTest COMMAND test_volume)

add_executable(test_coordinate_system
    geometry/test_coordinate_system.cpp
)
target_include_directories(test_coordinate_system PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_coordinate_system PRIVATE optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME CoordinateSystemTest COMMAND test_coordinate_system)

add_executable(test_indexing
    geometry/test_indexing.cpp
)
target_include_directories(test_indexing PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_indexing PRIVATE optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME IndexingTest COMMAND test_indexing)

add_executable(test_voxel_dilation
    geometry/test_voxel_dilation.cpp
)
target_include_directories(test_voxel_dilation PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_voxel_dilation PRIVATE optirad_geometry GTest::gtest GTest::gtest_main)
# OpenMP so the parallel dilation path (the one used in production) is compiled
# and exercised, not only the sequential fallback.
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_voxel_dilation PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME VoxelDilationTest COMMAND test_voxel_dilation)

# ============================================================================
# UNIT TESTS (GoogleTest) - Utils Module
# ============================================================================

add_executable(test_logger
    utils/test_logger.cpp
)
target_include_directories(test_logger PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_logger PRIVATE optirad_core GTest::gtest GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_logger PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME LoggerTest COMMAND test_logger)

add_executable(test_mathutils
    utils/test_mathutils.cpp
)
target_include_directories(test_mathutils PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_mathutils PRIVATE optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME MathUtilsTest COMMAND test_mathutils)

add_executable(test_lbfgs_determinism optimization/test_lbfgs_determinism.cpp)
target_include_directories(test_lbfgs_determinism PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_lbfgs_determinism PRIVATE optirad_optimization GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_lbfgs_determinism PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME LbfgsDeterminismTest COMMAND test_lbfgs_determinism)

# ============================================================================
# LEGACY TEST REGISTRATION (Manual tests)
# ============================================================================

add_test(NAME LBFGSOptimizerTest COMMAND test_lbfgs_optimizer)
add_executable(test_optimization_logging optimization/test_optimization_logging.cpp)
target_link_libraries(test_optimization_logging PRIVATE optirad_optimization GTest::gtest_main)
add_test(NAME OptimizationLoggingTest COMMAND test_optimization_logging)

add_executable(test_normal_tissue_objective optimization/test_normal_tissue_objective.cpp)
target_link_libraries(test_normal_tissue_objective PRIVATE optirad_optimization GTest::gtest_main)
add_test(NAME NormalTissueObjectiveTest COMMAND test_normal_tissue_objective)

add_test(NAME DicomImporterTest COMMAND test_dicom_importer ${CMAKE_SOURCE_DIR}/data/dicom)

find_package(DCMTK QUIET)
if(DCMTK_FOUND)
    add_executable(test_dicom_exporter io/test_dicom_exporter.cpp)
    target_include_directories(test_dicom_exporter PRIVATE ${CMAKE_SOURCE_DIR}/src ${DCMTK_INCLUDE_DIRS})
    target_link_libraries(test_dicom_exporter PRIVATE optirad_io ${DCMTK_LIBRARIES} GTest::gtest_main)
    add_test(NAME DicomExporterTest COMMAND test_dicom_exporter)

    add_executable(test_rtplan_import io/test_rtplan_import.cpp)
    target_include_directories(test_rtplan_import PRIVATE ${CMAKE_SOURCE_DIR}/src ${DCMTK_INCLUDE_DIRS})
    target_link_libraries(test_rtplan_import PRIVATE optirad_workflow ${DCMTK_LIBRARIES} GTest::gtest_main)
    target_compile_definitions(test_rtplan_import PRIVATE OPTIRAD_DATA_DIR="${CMAKE_SOURCE_DIR}/data" OPTIRAD_HAS_DCMTK)
    add_test(NAME RTPlanImportTest COMMAND test_rtplan_import)

    add_executable(test_vmat_export io/test_vmat_export.cpp)
    target_include_directories(test_vmat_export PRIVATE ${CMAKE_SOURCE_DIR}/src ${DCMTK_INCLUDE_DIRS})
    target_link_libraries(test_vmat_export PRIVATE optirad_workflow ${DCMTK_LIBRARIES} GTest::gtest_main)
    add_test(NAME VmatExportTest COMMAND test_vmat_export)

    add_executable(test_rtstruct_determinism io/test_rtstruct_determinism.cpp)
    target_include_directories(test_rtstruct_determinism PRIVATE ${CMAKE_SOURCE_DIR}/src)
    target_link_libraries(test_rtstruct_determinism PRIVATE optirad_io GTest::gtest_main)
    target_compile_definitions(test_rtstruct_determinism PRIVATE OPTIRAD_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
    add_test(NAME RTStructDeterminismTest COMMAND test_rtstruct_determinism)

    add_executable(test_rtstruct_edge_cases io/test_rtstruct_edge_cases.cpp)
    target_include_directories(test_rtstruct_edge_cases PRIVATE ${CMAKE_SOURCE_DIR}/src ${DCMTK_INCLUDE_DIRS})
    target_link_libraries(test_rtstruct_edge_cases PRIVATE optirad_io ${DCMTK_LIBRARIES} GTest::gtest_main)
    add_test(NAME RTStructEdgeCaseTest COMMAND test_rtstruct_edge_cases)
endif()

# ============================================================================
# UNIT TESTS (GoogleTest) - Phase-Space Module
# ============================================================================

add_executable(test_iaea_header_parser
    phsp/test_iaea_header_parser.cpp
)
target_include_directories(test_iaea_header_parser PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_iaea_header_parser PRIVATE optirad_phsp GTest::gtest GTest::gtest_main)
target_compile_definitions(test_iaea_header_parser PRIVATE OPTIRAD_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
add_test(NAME IAEAHeaderParserTest COMMAND test_iaea_header_parser)

add_executable(test_iaea_phsp_reader
    phsp/test_iaea_phsp_reader.cpp
)
target_include_directories(test_iaea_phsp_reader PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_iaea_phsp_reader PRIVATE optirad_phsp GTest::gtest GTest::gtest_main)
target_compile_definitions(test_iaea_phsp_reader PRIVATE OPTIRAD_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
add_test(NAME IAEAPhspReaderTest COMMAND test_iaea_phsp_reader)

add_executable(test_phase_space_data
    phsp/test_phase_space_data.cpp
)
target_include_directories(test_phase_space_data PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_phase_space_data PRIVATE optirad_phsp GTest::gtest GTest::gtest_main)
add_test(NAME PhaseSpaceDataTest COMMAND test_phase_space_data)

add_executable(test_phase_space_beam_source
    phsp/test_phase_space_beam_source.cpp
)
target_include_directories(test_phase_space_beam_source PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_phase_space_beam_source PRIVATE optirad_phsp optirad_core GTest::gtest GTest::gtest_main)
target_compile_definitions(test_phase_space_beam_source PRIVATE OPTIRAD_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
add_test(NAME PhaseSpaceBeamSourceTest COMMAND test_phase_space_beam_source)

# ============================================================================
# UNIT TESTS (GoogleTest) - Dose Module
# ============================================================================

add_executable(test_fft2d
    dose/test_fft2d.cpp
)
target_include_directories(test_fft2d PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_fft2d PRIVATE optirad_dose GTest::gtest GTest::gtest_main)
add_test(NAME FFT2DTest COMMAND test_fft2d)

add_executable(test_grid_interpolant2d
    dose/test_grid_interpolant2d.cpp
)
target_include_directories(test_grid_interpolant2d PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_grid_interpolant2d PRIVATE optirad_dose GTest::gtest GTest::gtest_main)
add_test(NAME GridInterpolant2DTest COMMAND test_grid_interpolant2d)

add_executable(test_siddon_ray_tracer
    dose/test_siddon_ray_tracer.cpp
)
target_include_directories(test_siddon_ray_tracer PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_siddon_ray_tracer PRIVATE optirad_dose optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME SiddonRayTracerTest COMMAND test_siddon_ray_tracer)

# Geometric yardstick for both ray tracers; see tests/RayTracerOracle.hpp.
add_executable(test_ray_tracer_oracle
    dose/test_ray_tracer_oracle.cpp
)
target_include_directories(test_ray_tracer_oracle PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_ray_tracer_oracle PRIVATE optirad_dose optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME RayTracerOracleTest COMMAND test_ray_tracer_oracle)

add_executable(test_ssd_calculator
    dose/test_ssd_calculator.cpp
)
target_include_directories(test_ssd_calculator PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_ssd_calculator PRIVATE optirad_dose optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME SSDCalculatorTest COMMAND test_ssd_calculator)

add_executable(test_rad_depth_calculator
    dose/test_rad_depth_calculator.cpp
)
target_include_directories(test_rad_depth_calculator PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_rad_depth_calculator PRIVATE optirad_dose optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME RadDepthCalculatorTest COMMAND test_rad_depth_calculator)

add_executable(test_dose_engine
    dose/test_dose_engine.cpp
)
target_include_directories(test_dose_engine PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_dose_engine PRIVATE optirad_dose optirad_geometry optirad_core GTest::gtest GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_dose_engine PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME DoseEngineTest COMMAND test_dose_engine)

# CUDA gather-CSR build: bitwise identity of the parallel (OpenMP-over-beams) record sort against
# a serial build at 1/2/4/8 threads, plus the out-of-range record guard. Needs the CUDA-enabled
# optirad_dose (OPTIRAD_HAS_CUDA propagates PUBLIC from it) and OpenMP for omp_set_num_threads.
add_executable(test_cuda_gather_csr
    dose/test_cuda_gather_csr.cpp
)
target_include_directories(test_cuda_gather_csr PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_cuda_gather_csr PRIVATE optirad_dose GTest::gtest GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_cuda_gather_csr PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME CudaGatherCsrTest COMMAND test_cuda_gather_csr)

# CUDA device scheduling: the process must put the primary context in blocking-sync mode so the
# per-beam stream syncs of CudaRayTracer park instead of spinning. Asserted through
# cudaDeviceScheduleFlags() (i.e. cudaGetDeviceFlags), which is the only observable that proves the
# flag really took, and re-checked after a CUDA backend has created the context. The source-tree
# define lets the same binary check that the app entry points still call the configurator.
add_executable(test_cuda_device_scheduling
    dose/test_cuda_device_scheduling.cpp
)
target_include_directories(test_cuda_device_scheduling PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_compile_definitions(test_cuda_device_scheduling PRIVATE OPTIRAD_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
target_link_libraries(test_cuda_device_scheduling PRIVATE optirad_dose GTest::gtest GTest::gtest_main)
if(OPTIRAD_ENABLE_CUDA)
    # The suite also inspects the primary context directly (cuDevicePrimaryCtxGetState) to prove
    # that configuring does not create it; optirad_dose links the driver PRIVATELY, so the include
    # path and the library have to come in here.
    find_package(CUDAToolkit REQUIRED)
    target_include_directories(test_cuda_device_scheduling PRIVATE ${CUDAToolkit_INCLUDE_DIRS})
    target_link_libraries(test_cuda_device_scheduling PRIVATE CUDA::cuda_driver)
endif()
add_test(NAME CudaDeviceSchedulingTest COMMAND test_cuda_device_scheduling)

# Schedule-field masking: CU_CTX_SCHED_* is a mutually exclusive enum, so a pre-existing SPIN/YIELD
# must be REPLACED, not OR-ed (0x1|0x4 = 0x5 is rejected with CUDA_ERROR_INVALID_VALUE, which would
# push the code into the cudaSetDeviceFlags fallback and create the context early). The pre-state
# has to be seeded before the process's only apply and the apply is one-shot, so each mode runs in
# its own process and CTest registers the binary three times (Yield, Spin, Race). CUDA-only:
# without a device there is no primary context to seed.
if(OPTIRAD_ENABLE_CUDA)
    add_executable(test_cuda_device_scheduling_flags
        dose/test_cuda_device_scheduling_flags.cpp
    )
    target_include_directories(test_cuda_device_scheduling_flags PRIVATE
        ${CMAKE_SOURCE_DIR}/src ${CUDAToolkit_INCLUDE_DIRS})
    target_link_libraries(test_cuda_device_scheduling_flags PRIVATE
        optirad_dose CUDA::cuda_driver GTest::gtest GTest::gtest_main)
    add_test(NAME CudaDeviceSchedulingFlagsYieldTest
        COMMAND test_cuda_device_scheduling_flags)
    set_tests_properties(CudaDeviceSchedulingFlagsYieldTest PROPERTIES
        ENVIRONMENT "OPTIRAD_PREEXISTING_SCHED=yield")
    add_test(NAME CudaDeviceSchedulingFlagsSpinTest
        COMMAND test_cuda_device_scheduling_flags)
    set_tests_properties(CudaDeviceSchedulingFlagsSpinTest PROPERTIES
        ENVIRONMENT "OPTIRAD_PREEXISTING_SCHED=spin")
    # Pristine flags, eight threads racing the process's first call: the main scheduling binary's
    # global environment already applies the flags before any test body, so the real race can only
    # be observed in a process that starts here.
    add_test(NAME CudaDeviceSchedulingRaceTest
        COMMAND test_cuda_device_scheduling_flags)
    set_tests_properties(CudaDeviceSchedulingRaceTest PROPERTIES
        ENVIRONMENT "OPTIRAD_PREEXISTING_SCHED=race")
endif()

# The non-CUDA stub TU is only compiled into optirad_dose when OPTIRAD_ENABLE_CUDA is OFF, i.e.
# only the CI gate ever builds it. Compile it into its own test in every configuration so the
# stub contract (false / 0, no CUDA calls) is checked here too. It must NOT link optirad_dose:
# with CUDA on that would pull in the .cu implementation and collide with the stub symbols.
add_executable(test_cuda_device_scheduling_stub
    dose/test_cuda_device_scheduling_stub.cpp
    ${CMAKE_SOURCE_DIR}/src/dose/CudaDeviceScheduling.cpp
)
target_include_directories(test_cuda_device_scheduling_stub PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_cuda_device_scheduling_stub PRIVATE GTest::gtest GTest::gtest_main)
add_test(NAME CudaDeviceSchedulingStubTest COMMAND test_cuda_device_scheduling_stub)

add_executable(test_gamma_analysis
    validation/test_gamma_analysis.cpp
)
target_include_directories(test_gamma_analysis PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_gamma_analysis PRIVATE optirad_validation GTest::gtest GTest::gtest_main)
add_test(NAME GammaAnalysisTest COMMAND test_gamma_analysis)

add_executable(test_effective_output_calibration
    validation/test_effective_output_calibration.cpp
)
target_include_directories(test_effective_output_calibration PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_effective_output_calibration PRIVATE optirad_validation GTest::gtest GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_effective_output_calibration PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME EffectiveOutputCalibrationTest COMMAND test_effective_output_calibration)

add_executable(test_water_phantom
    validation/test_water_phantom.cpp
)
target_include_directories(test_water_phantom PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_water_phantom PRIVATE optirad_validation GTest::gtest GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_water_phantom PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME WaterPhantomBenchmark COMMAND test_water_phantom)

add_executable(test_slab_phantom
    validation/test_slab_phantom.cpp
)
target_include_directories(test_slab_phantom PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_slab_phantom PRIVATE optirad_validation GTest::gtest GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_slab_phantom PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME SlabPhantomBenchmark COMMAND test_slab_phantom)

add_executable(test_dose_decision_metrics
    validation/test_dose_decision_metrics.cpp
)
target_include_directories(test_dose_decision_metrics PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_dose_decision_metrics PRIVATE optirad_validation GTest::gtest GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_dose_decision_metrics PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME DoseDecisionMetricsTest COMMAND test_dose_decision_metrics)

# Phase-space reference engine: synthetic IAEA pair written to a temp directory (so the scoring
# maths is checked without the public dataset) plus one guarded real-data conservation test that
# GTEST_SKIP()s when data/machines/Varian_TrueBeam6MV is absent.
add_executable(test_phase_space_reference_engine
    validation/test_phase_space_reference_engine.cpp
)
target_include_directories(test_phase_space_reference_engine PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_phase_space_reference_engine PRIVATE optirad_validation optirad_phsp optirad_dose optirad_geometry optirad_core GTest::gtest GTest::gtest_main)
target_compile_definitions(test_phase_space_reference_engine PRIVATE OPTIRAD_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_phase_space_reference_engine PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME PhaseSpaceReferenceEngineTest COMMAND test_phase_space_reference_engine)

add_executable(test_vmat
    validation/test_vmat.cpp
)
target_include_directories(test_vmat PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_vmat PRIVATE optirad_validation optirad_sequencing optirad_workflow GTest::gtest GTest::gtest_main)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_vmat PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME VmatTest COMMAND test_vmat)

if(TARGET optirad_gui)
    add_executable(test_panel_layout gui/test_panel_layout.cpp)
    target_link_libraries(test_panel_layout PRIVATE optirad_gui GTest::gtest_main)
    # The font-coverage guard scans the GUI sources, so it needs to know where they are.
    target_compile_definitions(test_panel_layout PRIVATE
        OPTIRAD_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
    add_test(NAME PanelLayoutTest COMMAND test_panel_layout)

    add_executable(test_delivery_playback gui/test_delivery_playback.cpp)
    target_link_libraries(test_delivery_playback PRIVATE optirad_gui GTest::gtest_main)
    add_test(NAME DeliveryPlaybackTest COMMAND test_delivery_playback)

    add_executable(test_bev_renderer gui/test_bev_renderer.cpp)
    target_link_libraries(test_bev_renderer PRIVATE optirad_gui GTest::gtest_main)
    add_test(NAME BevRendererTest COMMAND test_bev_renderer)

    add_executable(test_dao_progress_gui gui/test_dao_progress.cpp)
    target_link_libraries(test_dao_progress_gui PRIVATE optirad_gui GTest::gtest_main)
    add_test(NAME DaoProgressGuiTest COMMAND test_dao_progress_gui)

    if(DCMTK_FOUND)
        add_executable(test_patient_import_gui gui/test_patient_import.cpp)
        target_include_directories(test_patient_import_gui PRIVATE ${DCMTK_INCLUDE_DIRS})
        target_link_libraries(test_patient_import_gui PRIVATE optirad_gui ${DCMTK_LIBRARIES} GTest::gtest_main)
        add_test(NAME PatientImportGuiTest COMMAND test_patient_import_gui)
    endif()
endif()

add_executable(test_fluence_dose_model
    validation/test_fluence_dose_model.cpp
)
target_include_directories(test_fluence_dose_model PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_fluence_dose_model PRIVATE optirad_validation GTest::gtest GTest::gtest_main)
target_compile_definitions(test_fluence_dose_model PRIVATE
    OPTIRAD_DATA_DIR="${CMAKE_SOURCE_DIR}/data"
    $<$<BOOL:${DCMTK_FOUND}>:OPTIRAD_HAS_DCMTK>)
if(OpenMP_CXX_FOUND)
    target_link_libraries(test_fluence_dose_model PRIVATE OpenMP::OpenMP_CXX)
endif()
add_test(NAME FluenceDoseModelTest COMMAND test_fluence_dose_model)

# ============================================================================
# UNIT TESTS (GoogleTest) - Segmentation Module
# ============================================================================

add_executable(test_body_contour_generator
    segmentation/test_body_contour_generator.cpp
)
target_include_directories(test_body_contour_generator PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_body_contour_generator PRIVATE optirad_segmentation optirad_geometry GTest::gtest GTest::gtest_main)
add_test(NAME BodyContourGeneratorTest COMMAND test_body_contour_generator)

# ============================================================================
# UNIT TESTS (GoogleTest) - Sequencing Module
# ============================================================================

add_executable(test_mlc_geometry
    sequencing/test_mlc_geometry.cpp
)
target_include_directories(test_mlc_geometry PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_mlc_geometry PRIVATE optirad_sequencing GTest::gtest GTest::gtest_main)
add_test(NAME MlcGeometryTest COMMAND test_mlc_geometry)

add_executable(test_aperture_fluence
    sequencing/test_aperture_fluence.cpp
)
target_include_directories(test_aperture_fluence PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_aperture_fluence PRIVATE optirad_sequencing GTest::gtest GTest::gtest_main)
add_test(NAME ApertureFluenceTransmissionTest COMMAND test_aperture_fluence)

add_executable(test_deliverable_dose_transmission
    sequencing/test_deliverable_dose_transmission.cpp
)
target_include_directories(test_deliverable_dose_transmission PRIVATE ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(test_deliverable_dose_transmission PRIVATE optirad_sequencing optirad_workflow GTest::gtest GTest::gtest_main)
add_test(NAME DeliverableDoseTransmissionTest COMMAND test_deliverable_dose_transmission)
