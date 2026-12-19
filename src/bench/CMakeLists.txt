# Metric microbenchmark (milestone 07); not part of CTest.
add_executable(mplus_bench mplus_bench.cxx)
target_link_libraries(mplus_bench PRIVATE Mplus::core)
