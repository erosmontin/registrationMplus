cmake_minimum_required(VERSION 3.16)
project(Mplus VERSION 2.1.0 LANGUAGES CXX)

find_package(ITK 5.4.8 REQUIRED)
# ITK_USE_FILE registers the ImageIO/TransformIO factories used by the CLIs and tests.
include(${ITK_USE_FILE})
option(MPLUS_BUILD_LEGACY "Build the legacy 3DReg* executables (needs Boost)" ON)
option(MPLUS_BUILD_PYTHON "Build the nanobind Python module mplus._mplus" OFF)
option(MPLUS_ENABLE_CUDA "Build optional CUDA transformation, metric and spatial-prior execution" OFF)
if(MPLUS_BUILD_LEGACY)
  find_package(Boost REQUIRED COMPONENTS program_options)
endif()
find_package(OpenMP)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin)

# Header-only Mplus metric library (itkMplus and its NGF/MSE/NMI sub-metrics).
add_library(mplus_metrics INTERFACE)
add_library(Mplus::metrics ALIAS mplus_metrics)
target_include_directories(mplus_metrics INTERFACE
  # itkMplus.h uses the dependency-free mplus/DerivativeComposition.h.
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/core/include>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/Metrics/Mplus>
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/Metrics/NGF/NGFImageMetric/NGFImageToImageMetric/Code>
  $<INSTALL_INTERFACE:include>
  $<INSTALL_INTERFACE:include/mplus/Metrics/Mplus>
  $<INSTALL_INTERFACE:include/mplus/Metrics/NGF/NGFImageMetric/NGFImageToImageMetric/Code>)
target_compile_features(mplus_metrics INTERFACE cxx_std_17)
target_link_libraries(mplus_metrics INTERFACE ${ITK_LIBRARIES})
if(OpenMP_CXX_FOUND)
  target_link_libraries(mplus_metrics INTERFACE OpenMP::OpenMP_CXX)
else()
  message(WARNING "OpenMP not found: derivative-combine loops will run single-threaded.")
endif()
if(MPLUS_ENABLE_CUDA)
  enable_language(CUDA)
  find_package(CUDAToolkit REQUIRED)
  if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
    set(CMAKE_CUDA_ARCHITECTURES native)
  endif()
  add_library(mplus_cuda STATIC Metrics/Mplus/cuda/SeededDistanceTransform.cu
    Metrics/Mplus/cuda/Execution.cu Metrics/Mplus/cuda/BSplineMSE.cu Metrics/Mplus/cuda/SpatialRegularizer.cu)
  target_compile_features(mplus_cuda PUBLIC cxx_std_17)
  set_target_properties(mplus_cuda PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON)
  target_compile_options(mplus_cuda PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--fmad=false>)
  set_target_properties(mplus_cuda PROPERTIES POSITION_INDEPENDENT_CODE ON CUDA_RUNTIME_LIBRARY Static)
  target_link_libraries(mplus_cuda PUBLIC CUDA::cudart_static)
  target_link_libraries(mplus_metrics INTERFACE mplus_cuda)
  target_compile_definitions(mplus_metrics INTERFACE MPLUS_WITH_CUDA)
endif()

add_subdirectory(core)
add_subdirectory(cli)
add_subdirectory(bench)
if(MPLUS_BUILD_LEGACY)
  add_subdirectory(3DRegistration)
endif()

include(CTest)
if(BUILD_TESTING AND MPLUS_BUILD_LEGACY)
  add_subdirectory(test)
endif()

if(MPLUS_BUILD_PYTHON)
  add_subdirectory(python)
endif()
