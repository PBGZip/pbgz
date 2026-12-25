cmake_minimum_required(VERSION 3.10)
project(pbgz_main VERSION 2.3.0 LANGUAGES C CXX)

# Set C++ standard (add these lines right after project declaration)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(PBGZ_ENABLE_COVERAGE "Build with gcov/lcov instrumentation" OFF)
if(PBGZ_ENABLE_COVERAGE)
    set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} --coverage -O0 -g")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} --coverage -O0 -g")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} --coverage")
endif()

add_subdirectory(src)
add_subdirectory(test)
