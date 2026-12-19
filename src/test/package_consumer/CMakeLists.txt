# Minimal downstream project used to verify the installed Mplus package.
cmake_minimum_required(VERSION 3.16)
project(MplusConsumer LANGUAGES CXX)
find_package(Mplus 2.0 REQUIRED)
add_executable(mplus_consumer main.cxx)
target_link_libraries(mplus_consumer PRIVATE Mplus::core)
