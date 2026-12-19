# Simplified v2 CLI; the legacy 3DReg* executables are built alongside it.
add_executable(mplus mplus.cxx)
target_link_libraries(mplus PRIVATE Mplus::core)
install(TARGETS mplus)
