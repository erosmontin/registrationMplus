# Legacy command-line programs. They keep their original sources and options;
# -fpermissive is retained only here for legacy code.
add_library(mplus_cli INTERFACE)
target_include_directories(mplus_cli INTERFACE ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/../includes)
target_link_libraries(mplus_cli INTERFACE Mplus::metrics Boost::program_options)
target_compile_options(mplus_cli INTERFACE $<$<CXX_COMPILER_ID:GNU>:-fpermissive>)

foreach(program 3DRegBsplines/src/3DRegBsplines 3DRegAffine/src/3DRegAffine 3DRegAffine/src/3DRegAffineMultiLevel
                3DRegAffine/src/3DRegSimilarity 3DRegCalibrate/src/3DRegCalibrate)
  get_filename_component(name ${program} NAME)
  add_executable(${name} ${program}.cxx)
  target_link_libraries(${name} PRIVATE mplus_cli)
endforeach()

install(TARGETS 3DRegBsplines 3DRegAffine 3DRegAffineMultiLevel 3DRegSimilarity 3DRegCalibrate
        RUNTIME DESTINATION bin)
