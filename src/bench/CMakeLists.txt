# Metric microbenchmark (milestone 07); not part of CTest.
add_executable(mplus_bench mplus_bench.cxx)
target_link_libraries(mplus_bench PRIVATE Mplus::core)

add_executable(mplus_phase_profile registration_phase_profile.cxx)
target_link_libraries(mplus_phase_profile PRIVATE Mplus::core)
