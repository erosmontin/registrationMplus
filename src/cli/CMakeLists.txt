# One public registration CLI; no legacy executables or Boost dependency.
add_executable(mplus mplus.cxx)
target_link_libraries(mplus PRIVATE Mplus::core)
install(TARGETS mplus)

add_executable(mplus-debug mplus-debug.cxx)
target_link_libraries(mplus-debug PRIVATE Mplus::core)
install(TARGETS mplus-debug RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR} COMPONENT visualization)
if(MPLUS_BUILD_PYTHON)
  # Wheels carry the same native CLI/renderer; Python entry points only exec them.
  install(TARGETS mplus mplus-debug RUNTIME DESTINATION mplus/bin COMPONENT python)
endif()
