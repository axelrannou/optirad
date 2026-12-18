add_library(optirad_validation
    EffectiveOutputCalibration.cpp
    GammaAnalysis.cpp
    DoseDecisionMetrics.cpp
    DoseRawIO.cpp
    PhaseSpaceReferenceEngine.cpp
    SlabPhantom.cpp
    WaterPhantom.cpp
)

target_include_directories(optirad_validation PUBLIC ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_SOURCE_DIR}/src)
target_link_libraries(optirad_validation PUBLIC optirad_workflow optirad_io optirad_dose optirad_core optirad_geometry)
# PUBLIC because PhaseSpaceReferenceEngine.hpp is on this target's public header surface and names
# std::vector<std::shared_ptr<PhaseSpaceBeamSource>> in its interface: consumers that call
# setBeamSources need optirad_phsp's symbols, and relying on each of them to list optirad_phsp
# themselves would hold only for the consumers that happen to do so today.
target_link_libraries(optirad_validation PUBLIC optirad_phsp)

find_package(OpenMP QUIET)
if(OpenMP_CXX_FOUND)
    target_link_libraries(optirad_validation PRIVATE OpenMP::OpenMP_CXX)
endif()
