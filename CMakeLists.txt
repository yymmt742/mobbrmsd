cmake_minimum_required( VERSION 3.14 )
project( mobbrmsd LANGUAGES C Fortran )

# Safety net
if(PROJECT_SOURCE_DIR STREQUAL PROJECT_BINARY_DIR)
  message(FATAL_ERROR
    "In-source builds not allowed. Please make a new directory (called a build directory) and run CMake from there.\n"
    )
endif()

cmake_policy( SET CMP0076 NEW )
set( CMAKE_POSITION_INDEPENDENT_CODE ON )

find_package(OpenMP QUIET)

#set(BLA_STATIC ON)

if( USE_EXTERNAL_LAPACK )
  #foreach(var Intel10_64ilp_seq OpenBLAS)
  foreach(var OpenBLAS)
    set(BLA_VENDOR ${var})
    find_package(BLAS QUIET)
    find_package(LAPACK QUIET)
    if( BLAS_FOUND AND LAPACK_FOUND )
      message(STATUS "Found BLAS and LAPACK with BLA_VENDOR=${BLA_VENDOR}")
      break()
    else()
      message(STATUS "Not found BLAS and LAPACK with BLA_VENDOR=${BLA_VENDOR}")
    endif( BLAS_FOUND AND LAPACK_FOUND )
    set(BLA_VENDOR)
    set(BLAS_FOUND)
    set(LAPACK_FOUND)
  endforeach()
endif()

set( mobbrmsd_PRECISIONS sp dp )
set( mobbrmsd_DIMENTIONS 2d 3d xd )

if(CMAKE_BUILD_TYPE MATCHES "Debug")
  enable_testing()
  include( CTest )
  find_package(unittest QUIET)
  if(NOT unittest_FOUND)
    include(FetchContent)
    FetchContent_Declare(
      unittest
      GIT_REPOSITORY https://github.com/yymmt742/unittest
      GIT_TAG origin/main
      GIT_PROGRESS TRUE
      )
    set(CMAKE_MAXIMUM_RANK 2)
    set(UNITTEST_BUILD_TESTING OFF CACHE BOOL "" FORCE)
    FetchContent_MakeAvailable(unittest)
    set(unittest_INCLUDE_DIRS ${unittest_BINARY_DIR}/src/mod_files)
  else()
    set(unittest_INCLUDE_DIRS ${unittest_DIR}/mod_files)
  endif()
endif()

add_subdirectory( src )

option(GRMSD_BENCH "Download and build X-GRMSD binary for benchmarking (requires GCC or Clang)" OFF)
if(GRMSD_BENCH)
    enable_language(CXX)
    add_subdirectory(third_party/grmsd)
endif()

# Benchmark of the methods of the search through the Python interface, tests/test_bench_method.py.
#   cmake -S . -B build -DPYTHON_BENCH=ON
#   cmake --build build --target python_bench
# The package is installed in the build directory, and the environment of Python is not changed.
option(PYTHON_BENCH "Add the target python_bench, the benchmark of the Python interface (requires pip and pytest)" OFF)
set(PYTHON_BENCH_ARGS "" CACHE STRING "Arguments of pytest for python_bench, e.g. --bench-samples=10;--bench-limit=1")
set(PYTHON_BENCH_PIP_ARGS "" CACHE STRING "Arguments of pip for python_bench")
if(PYTHON_BENCH AND NOT SKBUILD)
  find_package(Python 3.9 REQUIRED COMPONENTS Interpreter)
  set(bench_dir ${CMAKE_CURRENT_BINARY_DIR}/python_bench)
  file(MAKE_DIRECTORY ${bench_dir})
  add_custom_target(python_bench
    COMMAND ${Python_EXECUTABLE} -m pip install --no-deps --upgrade --target ${bench_dir}/site
            -C build-dir=${bench_dir}/build ${PYTHON_BENCH_PIP_ARGS} ${CMAKE_CURRENT_SOURCE_DIR}
    COMMAND ${CMAKE_COMMAND} -E env PYTHONPATH=${bench_dir}/site OMP_NUM_THREADS=1
            ${Python_EXECUTABLE} -m pytest ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_bench_method.py
            -v --run-bench --bench-output=${bench_dir}/bench_method.csv ${PYTHON_BENCH_ARGS}
    WORKING_DIRECTORY ${bench_dir}
    COMMENT "Benchmark of the methods of the search"
    USES_TERMINAL
    VERBATIM
    )
endif()
