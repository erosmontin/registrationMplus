# Header-only modular registration core (namespace mplus).
add_library(mplus_core INTERFACE)
add_library(Mplus::core ALIAS mplus_core)
target_include_directories(mplus_core INTERFACE
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
  $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/third_party>
  $<INSTALL_INTERFACE:include>
  $<INSTALL_INTERFACE:include/mplus/third_party>)
find_package(Threads REQUIRED)
target_link_libraries(mplus_core INTERFACE mplus_metrics Threads::Threads)
set_target_properties(mplus_metrics PROPERTIES EXPORT_NAME metrics)
set_target_properties(mplus_core PROPERTIES EXPORT_NAME core)

include(GNUInstallDirs)
install(FILES ${PROJECT_SOURCE_DIR}/../LICENSE ${PROJECT_SOURCE_DIR}/../THIRD_PARTY_NOTICES.md
        DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/Mplus)
install(DIRECTORY ${PROJECT_SOURCE_DIR}/third_party/licenses/
        DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/Mplus/third_party)
include(CMakePackageConfigHelpers)
install(DIRECTORY include/mplus DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(DIRECTORY ${PROJECT_SOURCE_DIR}/third_party/nlohmann DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/mplus/third_party)
# Keep the Metrics tree layout: itkMplus.h includes ../NGF/... relatively.
install(DIRECTORY ${PROJECT_SOURCE_DIR}/Metrics DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/mplus FILES_MATCHING PATTERN "*.h" PATTERN "*.hxx" PATTERN "*.txx")
if(TARGET mplus_cuda)
  install(TARGETS mplus_cuda EXPORT MplusTargets)
endif()
install(TARGETS mplus_metrics mplus_core EXPORT MplusTargets)
install(EXPORT MplusTargets NAMESPACE Mplus:: DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Mplus)
configure_package_config_file(cmake/MplusConfig.cmake.in ${CMAKE_CURRENT_BINARY_DIR}/MplusConfig.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Mplus)
write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/MplusConfigVersion.cmake COMPATIBILITY SameMajorVersion)
install(FILES ${CMAKE_CURRENT_BINARY_DIR}/MplusConfig.cmake ${CMAKE_CURRENT_BINARY_DIR}/MplusConfigVersion.cmake
        DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/Mplus)
