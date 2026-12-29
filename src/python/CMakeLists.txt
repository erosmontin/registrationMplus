# nanobind module mplus._mplus; the pure-Python package lives in python/mplus.
find_package(Python 3.8 REQUIRED COMPONENTS Interpreter Development.Module)
execute_process(COMMAND ${Python_EXECUTABLE} -m nanobind --cmake_dir
                OUTPUT_STRIP_TRAILING_WHITESPACE OUTPUT_VARIABLE nanobind_ROOT)
find_package(nanobind CONFIG REQUIRED)

nanobind_add_module(_mplus NB_STATIC _mplus.cxx)
target_link_libraries(_mplus PRIVATE Mplus::core)
# Build-tree package: build/python/mplus/{__init__.py,_mplus*.so}
set(MPLUS_PY_DIR "${CMAKE_BINARY_DIR}/python/mplus")
# Create the directory before copying. Otherwise some CMake versions treat
# a nonexistent configure_file destination as a file, blocking module linking.
if(EXISTS "${MPLUS_PY_DIR}" AND NOT IS_DIRECTORY "${MPLUS_PY_DIR}")
  message(FATAL_ERROR "Stale build artifact is not a directory: ${MPLUS_PY_DIR}. Rename that generated file or use a fresh build directory.")
endif()
file(MAKE_DIRECTORY "${MPLUS_PY_DIR}")
set_target_properties(_mplus PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${MPLUS_PY_DIR}")
set(MPLUS_PYTHON_SOURCES mplus/__init__.py mplus/animate.py mplus/calibration.py mplus/safeguards.py mplus/dataset.py mplus/workflow.py mplus/cli.py mplus/external.py)
foreach(source ${MPLUS_PYTHON_SOURCES})
  get_filename_component(filename "${source}" NAME)
  configure_file("${source}" "${MPLUS_PY_DIR}/${filename}" COPYONLY)
endforeach()
install(TARGETS _mplus LIBRARY DESTINATION mplus COMPONENT python)
install(FILES ${MPLUS_PYTHON_SOURCES} DESTINATION mplus COMPONENT python)
install(FILES ${PROJECT_SOURCE_DIR}/../THIRD_PARTY_NOTICES.md DESTINATION mplus/licenses COMPONENT python)
install(DIRECTORY ${PROJECT_SOURCE_DIR}/third_party/licenses/ DESTINATION mplus/licenses COMPONENT python)

if(BUILD_TESTING)
  set(MPLUS_TEMP_DIR "${PROJECT_SOURCE_DIR}/../workspace/cache/tmp")
  file(MAKE_DIRECTORY "${MPLUS_TEMP_DIR}")
  set(MPLUS_PYABLE_SOURCE "" CACHE PATH "Optional matching Pyable source for integration tests")
  add_test(NAME python_api COMMAND ${Python_EXECUTABLE} -m unittest discover -s ${CMAKE_CURRENT_SOURCE_DIR}/tests -v)
  set_tests_properties(python_api PROPERTIES ENVIRONMENT "PYTHONPATH=${CMAKE_BINARY_DIR}/python:${MPLUS_PYABLE_SOURCE};MPLUS_CLI=$<TARGET_FILE:mplus>;TMPDIR=${MPLUS_TEMP_DIR};PYTHONDONTWRITEBYTECODE=1")
endif()
