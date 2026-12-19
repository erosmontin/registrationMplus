cmake_minimum_required(VERSION 2.8.6 FATAL_ERROR)
 
PROJECT(EROS)
  find_package(ITK 5.4 REQUIRED)
  include(${ITK_USE_FILE})
  set(ITK_LIBRARIES ${ITK_LIBRARIES})



# Output directories.

if(WIN32)
  # Some libraries (e.g. vxl libs) have no dllexport markup, so we can
  # build full shared libraries only with the GNU toolchain.
  if(CMAKE_COMPILER_IS_GNUCXX)
    # CMake adds --enable-all-exports on Cygwin (since Cygwin is
    # supposed to be UNIX-like), but we need to add it explicitly for
    # a native windows build with the MinGW tools.
    if(MINGW)
      set(CMAKE_SHARED_LIBRARY_CREATE_C_FLAGS
        "-shared -Wl,--export-all-symbols -Wl,--enable-auto-import")
      set(CMAKE_SHARED_LIBRARY_CREATE_CXX_FLAGS
        "-shared -Wl,--export-all-symbols -Wl,--enable-auto-import")
      set(CMAKE_EXE_LINKER_FLAGS "-Wl,--enable-auto-import")
    endif(MINGW)
  else(CMAKE_COMPILER_IS_GNUCXX)
   if(BUILD_SHARED_LIBS)
     set(ITK_LIBRARY_BUILD_TYPE "SHARED")
   else(BUILD_SHARED_LIBS)
     set(ITK_LIBRARY_BUILD_TYPE "STATIC")
   endif(BUILD_SHARED_LIBS)
   set(BUILD_SHARED_LIBS ON)
  endif(CMAKE_COMPILER_IS_GNUCXX)
endif(WIN32)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fpermissive")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "../../../bin/")
set(CMAKE_CXX_STANDARD 17) 

ADD_SUBDIRECTORY(3DRegistration)
# ADD_SUBDIRECTORY(test)

include(CTest)
if(BUILD_TESTING)
  add_executable(metric_config_regression test/metric_config_regression.cxx)
  add_executable(disabled_metric_regression test/disabled_metric_regression.cxx)
  add_executable(sampling_seed_regression test/sampling_seed_regression.cxx)
  add_executable(ngf_kernel_derivative_regression test/ngf_kernel_derivative_regression.cxx)
  add_executable(mplus_transform_derivative_regression test/mplus_transform_derivative_regression.cxx)
  target_link_libraries(disabled_metric_regression ${ITK_LIBRARIES})
  target_link_libraries(sampling_seed_regression ${ITK_LIBRARIES})
  target_link_libraries(ngf_kernel_derivative_regression ${ITK_LIBRARIES})
  target_link_libraries(mplus_transform_derivative_regression ${ITK_LIBRARIES})
  set_target_properties(metric_config_regression disabled_metric_regression sampling_seed_regression
    ngf_kernel_derivative_regression mplus_transform_derivative_regression
    PROPERTIES RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/tests")
  add_test(NAME metric_config_regression COMMAND metric_config_regression)
  add_test(NAME disabled_metric_regression COMMAND disabled_metric_regression)
  add_test(NAME sampling_seed_regression COMMAND sampling_seed_regression)
  add_test(NAME ngf_kernel_derivative_regression COMMAND ngf_kernel_derivative_regression)
  add_test(NAME mplus_transform_derivative_regression COMMAND mplus_transform_derivative_regression)
endif()
