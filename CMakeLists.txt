# pyepa-ng: Python bindings for EPA-ng.
#
# This file deliberately does NOT add_subdirectory() EPA-ng's top-level CMakeLists.txt: that one
# forces the build type, overwrites CMAKE_CXX_FLAGS, may download dependencies, writes binaries into
# the source tree and adds the test-suite to the default build. Instead we build:
#   * libpll-2 + pll-modules through their own CMake (static, PIC),
#   * the subset of genesis used by EPA-ng as our own static target (genesis' CMake writes its
#     library into its source tree),
#   * EPA-ng's sources minus main.cpp and the translation units we replace (see src/cpp/overrides),
#   * the pybind11 extension module `pyepang._epang`.
cmake_minimum_required(VERSION 3.18...3.31)

# Some vendored CMakeLists still declare very old minimum versions (needed by CMake >= 4).
set(CMAKE_POLICY_VERSION_MINIMUM 3.5)

project(pyepang LANGUAGES C CXX)

set(EPA_DIR "${CMAKE_CURRENT_SOURCE_DIR}/vendor/epa-ng")
set(PYEPANG_EPA_VERSION "0.3.9-pre" CACHE STRING "Version string of the vendored EPA-ng")

if(NOT EXISTS "${EPA_DIR}/src/core/place.cpp"
   OR NOT EXISTS "${EPA_DIR}/libs/pll-modules/libs/libpll/src/pll.h"
   OR NOT EXISTS "${EPA_DIR}/libs/genesis/lib/genesis/genesis.hpp")
  message(FATAL_ERROR
    "EPA-ng sources not found. Run: git submodule update --init --recursive")
endif()

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(PYEPANG_OPENMP "Build with OpenMP multithreading" ON)
option(PYEPANG_SIMD_RATE_SCALERS
  "Keep SIMD kernels when per-rate scalers are used (fixes EPA-ng dropping to scalar code for trees > 2000 tips)"
  ON)

# --------------------------------------------------------------------------------------------------
#   Global settings (apply to every target below, including vendored subprojects)
# --------------------------------------------------------------------------------------------------
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_C_VISIBILITY_PRESET hidden)
set(CMAKE_CXX_VISIBILITY_PRESET hidden)
set(CMAKE_VISIBILITY_INLINES_HIDDEN ON)
set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# EPA-ng's release build leaves C asserts enabled: inside a Python process a failed assert would
# abort the interpreter, so inputs are validated in src/cpp instead and asserts are compiled out.
add_compile_definitions(NDEBUG)

find_package(Python 3.12 REQUIRED COMPONENTS Interpreter Development.Module)
find_package(pybind11 CONFIG REQUIRED)
find_package(Threads REQUIRED)

if(PYEPANG_OPENMP)
  find_package(OpenMP COMPONENTS CXX)
  if(NOT OpenMP_CXX_FOUND)
    message(WARNING "OpenMP not found: building single-threaded")
  endif()
endif()

# --------------------------------------------------------------------------------------------------
#   libpll-2 + pll-modules
# --------------------------------------------------------------------------------------------------
set(BUILD_PLLMODULES_STATIC ON CACHE BOOL "" FORCE)
set(BUILD_PLLMODULES_SHARED OFF CACHE BOOL "" FORCE)
# PLLMODULES_LIBRARIES is an INTERNAL cache list appended to on each configure: reset it.
unset(PLLMODULES_LIBRARIES CACHE)
unset(PLL_LIBRARIES CACHE)
add_subdirectory("${EPA_DIR}/libs/pll-modules" "${CMAKE_CURRENT_BINARY_DIR}/pll-modules"
                 EXCLUDE_FROM_ALL)
set(PYEPANG_PLL_INCLUDES
  "${EPA_DIR}/libs/pll-modules/libs/libpll/src"
  "${EPA_DIR}/libs/pll-modules/src"
  "${EPA_DIR}/libs/pll-modules/src/algorithm"
  "${EPA_DIR}/libs/pll-modules/src/binary"
  "${EPA_DIR}/libs/pll-modules/src/msa"
  "${EPA_DIR}/libs/pll-modules/src/optimize"
  "${EPA_DIR}/libs/pll-modules/src/tree"
  "${EPA_DIR}/libs/pll-modules/src/util")

# Replace the single occurrence of `needle` by `replacement` in `haystack` (the content of the vendored file `source`)
function(pyepang_patch haystack source needle replacement)
  string(FIND "${${haystack}}" "${needle}" _first)
  string(FIND "${${haystack}}" "${needle}" _last REVERSE)
  if(_first EQUAL -1 OR NOT _first EQUAL _last)
    message(FATAL_ERROR "Could not find '${needle}' in ${source}: update the patch in CMakeLists.txt")
  endif()
  string(REPLACE "${needle}" "${replacement}" _patched "${${haystack}}")
  set(${haystack} "${_patched}" PARENT_SCOPE)
endfunction()

# --------------------------------------------------------------------------------------------------
#   genesis (utils + sequence modules only, without zlib, threads or OpenMP
# --------------------------------------------------------------------------------------------------
file(GLOB_RECURSE GENESIS_SOURCES CONFIGURE_DEPENDS
  "${EPA_DIR}/libs/genesis/lib/genesis/utils/*.cpp"
  "${EPA_DIR}/libs/genesis/lib/genesis/sequence/*.cpp")

# gzip_stream.cpp: without zlib, genesis compiled stub constructors that do not 
# intialize std:istream base. libstdc++ accepts tgat through a non-standard default constructor, 
# but libc++ does not. Patch the file to initialise the base explicitly.
set(_gzip_stream_in "${EPA_DIR}/libs/genesis/lib/genesis/utils/io/gzip_stream.cpp")
set(_gzip_stream_out "${CMAKE_CURRENT_BINARY_DIR}/patched/genesis/gzip_stream.cpp")
list(REMOVE_ITEM GENESIS_SOURCES "${_gzip_stream_in}")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_gzip_stream_in}")
file(READ "${_gzip_stream_in}" _gzip_stream)
foreach(_ctor
    "GzipIStream::GzipIStream( std::istream&, bool, std::size_t )"
    "GzipIStream::GzipIStream( std::streambuf*, bool, std::size_t )")
  pyepang_patch(_gzip_stream "${_gzip_stream_in}" "${_ctor}\n{" "${_ctor}\n    : std::istream( nullptr )\n{")
endforeach()
pyepang_patch(_gzip_stream "${_gzip_stream_in}"
  "    : StrictFStreamHolder<StrictIFStream>( \"\", std::ios_base::binary )\n{"
  "    : StrictFStreamHolder<StrictIFStream>( \"\", std::ios_base::binary )\n,    std::istream( nullptr )\n{")
file(WRITE "${_gzip_stream_out}.tmp" "${_gzip_stream}")
configure_file("${_gzip_stream_out}.tmp" "${_gzip_stream_out}" COPYONLY)

add_library(pyepang_genesis STATIC ${GENESIS_SOURCES} "${_gzip_stream_out}")
target_include_directories(pyepang_genesis PUBLIC "${EPA_DIR}/libs/genesis/lib")
target_link_libraries(pyepang_genesis PUBLIC Threads::Threads)
# genesis v0.26 relies on <limits> and <type_traits> being included transitively, 
# which newer libstdc++ and libc++ no longer do.
target_compile_options(pyepang_genesis PRIVATE
  -w "SHELL:-include limits" "SHELL:-include type_traits")

# --------------------------------------------------------------------------------------------------
#   EPA-ng core (everything except the CLI and the translation units we override)
# --------------------------------------------------------------------------------------------------
file(GLOB_RECURSE EPA_SOURCES CONFIGURE_DEPENDS "${EPA_DIR}/src/*.cpp")
list(REMOVE_ITEM EPA_SOURCES
  "${EPA_DIR}/src/main.cpp"           # CLI
  "${EPA_DIR}/src/core/place.cpp"     # file-based pipeline -> src/cpp/overrides/place.cpp
  "${EPA_DIR}/src/io/file_io.cpp")    # patched copy generated below

# file_io.cpp: optionally keep the SIMD attribute bits when enabling per-rate scalers.
set(_file_io_in "${EPA_DIR}/src/io/file_io.cpp")
set(_file_io_out "${CMAKE_CURRENT_BINARY_DIR}/patched/io/file_io.cpp")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${_file_io_in}")
file(READ "${_file_io_in}" _file_io)
if(PYEPANG_SIMD_RATE_SCALERS)
  pyepang_patch(_file_io "${_file_io_in}"
    "attributes = PLL_ATTRIB_RATE_SCALERS;"
    "attributes |= PLL_ATTRIB_RATE_SCALERS; /* pyepang: keep SIMD bits */")
endif()
file(WRITE "${_file_io_out}.tmp" "${_file_io}")
configure_file("${_file_io_out}.tmp" "${_file_io_out}" COPYONLY)

add_library(pyepang_core STATIC
  ${EPA_SOURCES}
  "${_file_io_out}"
  src/cpp/overrides/place.cpp
  src/cpp/reference.cpp)
target_include_directories(pyepang_core PUBLIC
  "${EPA_DIR}/src"
  "${EPA_DIR}/libs/cereal/include"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/cpp"
  ${PYEPANG_PLL_INCLUDES})
target_compile_definitions(pyepang_core PUBLIC "EPA_VERSION=\"${PYEPANG_EPA_VERSION}\"")
# EPA-ng uses std:back_inserter without including <iterator> (which libc++ doesn't seem to like).
target_compile_options(pyepang_core PRIVATE -w "SHELL:-include iterator")
target_link_libraries(pyepang_core PUBLIC pyepang_genesis ${PLLMODULES_LIBRARIES} m)
if(PYEPANG_OPENMP AND OpenMP_CXX_FOUND)
  target_compile_definitions(pyepang_core PUBLIC __OMP)
  target_link_libraries(pyepang_core PUBLIC OpenMP::OpenMP_CXX)
endif()

# --------------------------------------------------------------------------------------------------
#   Python extension
# --------------------------------------------------------------------------------------------------
pybind11_add_module(_epang MODULE src/cpp/module.cpp)
target_link_libraries(_epang PRIVATE pyepang_core)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  # do not re-export symbols of the static dependencies (libpll, genesis, ...)
  target_link_options(_epang PRIVATE "LINKER:--exclude-libs,ALL")
endif()

install(TARGETS _epang LIBRARY DESTINATION pyepang)
