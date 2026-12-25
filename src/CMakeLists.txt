cmake_minimum_required(VERSION 3.10)
project(pbgz VERSION 2.3.0 LANGUAGES C CXX)

# Add cmake directory to module path
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")

# Include build options
include(BuildOptions)

# Build type
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Define third-party library paths first (make these available globally)
set(THIRDPARTY_DIR ${CMAKE_SOURCE_DIR}/3rd_party)

# Include third-party library headers globally
include_directories(
    ${THIRDPARTY_DIR}/release/jsoncpp/include
    ${THIRDPARTY_DIR}/release/zstd/include
    ${THIRDPARTY_DIR}/release/hts/include
    ${THIRDPARTY_DIR}/release/intel/isa-l/include
    ${THIRDPARTY_DIR}/release/libdeflate/include
    ${THIRDPARTY_DIR}/release/bzip2/include
    ${THIRDPARTY_DIR}/release/zlib/include
    ${CMAKE_CURRENT_SOURCE_DIR}
)

set(REQUIRED_LIBS
    ${THIRDPARTY_DIR}/release/jsoncpp/lib/libjsoncpp.a
    ${THIRDPARTY_DIR}/release/zstd/lib/libzstd.a
    ${THIRDPARTY_DIR}/release/hts/lib/libhts.a
    ${THIRDPARTY_DIR}/release/intel/isa-l/lib/libisal.a
    ${THIRDPARTY_DIR}/release/libdeflate/lib/libdeflate.a
    ${THIRDPARTY_DIR}/release/bzip2/lib/libbz2.a
    ${THIRDPARTY_DIR}/release/zlib/lib/libz.a
)

add_subdirectory(coder)

# Find all core source files. main.cpp belongs to the CLI only.
file(GLOB PBGZ_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/*.cpp
                       ${CMAKE_CURRENT_SOURCE_DIR}/io/*.cpp
                       ${CMAKE_CURRENT_SOURCE_DIR}/log/*.cpp
                       ${CMAKE_CURRENT_SOURCE_DIR}/utils/*.cpp
                       ${CMAKE_CURRENT_SOURCE_DIR}/farmhash/src/farmhash.cc
)
list(REMOVE_ITEM PBGZ_SOURCES ${CMAKE_CURRENT_SOURCE_DIR}/main.cpp)

# pbgz_core is the embeddable library: file format, engines, actuators and coders.
# It must not contain main.cpp, and it must not depend on the CLI front end.
add_library(pbgz_core STATIC ${PBGZ_SOURCES})

target_include_directories(pbgz_core PUBLIC
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}
    ${THIRDPARTY_DIR}/release/jsoncpp/include
    ${THIRDPARTY_DIR}/release/zstd/include
    ${THIRDPARTY_DIR}/release/hts/include
    ${THIRDPARTY_DIR}/release/intel/isa-l/include
    ${THIRDPARTY_DIR}/release/libdeflate/include
    ${THIRDPARTY_DIR}/release/bzip2/include
    ${THIRDPARTY_DIR}/release/zlib/include
)

# PUBLIC because a static library's consumers need the same third-party archives
# and include paths to resolve its symbols.
target_link_libraries(pbgz_core PUBLIC
    pbgz_coder
    ${REQUIRED_LIBS}
    pthread
    curl
)

# Public C ABI. Kept as a separate archive so hosts can link only the stable
# surface; it depends on pbgz_core but not on the CLI.
add_library(pbgz_api STATIC
    ${CMAKE_CURRENT_SOURCE_DIR}/api/pbgz_api.cpp
    ${CMAKE_CURRENT_SOURCE_DIR}/api/pbgz_session.cpp
)
target_include_directories(pbgz_api PUBLIC
    ${CMAKE_SOURCE_DIR}/include
)
target_link_libraries(pbgz_api PUBLIC pbgz_core)

# htslib-facing bridge (sam_hdr_t/bam1_t <-> pbgz sessions). The htslib format
# driver is expected to link this archive.
add_library(pbgz_hts STATIC ${CMAKE_CURRENT_SOURCE_DIR}/hts/pbgz_hts.cpp)
target_include_directories(pbgz_hts PUBLIC
    ${CMAKE_SOURCE_DIR}/include
)
target_link_libraries(pbgz_hts PUBLIC pbgz_api)

# ARMv8.2 DotProd base packing: only coder_factory.cpp (the TU that uses
# packBases) is compiled with the DotProd extension, so the inline UDOT path in
# base_pack.h is used there. The rest of the program keeps the detected -march
# (incl. +nolse), so LSE atomics stay disabled everywhere else.
if(PBGZ_ARCH STREQUAL "arm64" AND PBGZ_CPU_HAS_DOTPROD)
    if(PBGZ_CPU_HAS_FP16)
        set(_pbgz_dot_march "armv8.2-a+dotprod+fp16")
    else()
        set(_pbgz_dot_march "armv8.2-a+dotprod")
    endif()
    set_source_files_properties(${CMAKE_CURRENT_SOURCE_DIR}/coder_factory.cpp PROPERTIES
        COMPILE_FLAGS "-march=${_pbgz_dot_march}"
        COMPILE_DEFINITIONS "PBGZ_BASEPACK_INLINE_DOT=1")
endif()

# Standalone CLI: unchanged user-facing binary, now linked against pbgz_core.
add_executable(pbgz ${CMAKE_CURRENT_SOURCE_DIR}/main.cpp)
target_link_libraries(pbgz PRIVATE pbgz_core)

if(APPLE)
    target_link_libraries(pbgz PRIVATE "-framework CoreServices")
endif()

install(TARGETS pbgz DESTINATION bin)
install(TARGETS pbgz_core ARCHIVE DESTINATION lib)
install(TARGETS pbgz_api ARCHIVE DESTINATION lib)
install(TARGETS pbgz_hts ARCHIVE DESTINATION lib)
install(DIRECTORY ${CMAKE_SOURCE_DIR}/include/pbgz DESTINATION include)

