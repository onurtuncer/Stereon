# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0

cmake_minimum_required(VERSION 3.30)
project(StereonCEModuleProbe LANGUAGES CXX)

# A small independent feasibility project, not a second kernel.
if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR
   NOT CMAKE_CXX_COMPILER_VERSION VERSION_EQUAL "16.2.0" OR
   NOT CMAKE_SYSTEM_NAME STREQUAL "Linux" OR
   NOT CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|amd64|AMD64)$")
    message(FATAL_ERROR "This probe requires Linux x86-64 GCC 16.2.0")
endif()

set(CMAKE_CXX_STANDARD 26)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_CXX_SCAN_FOR_MODULES ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_library(ce_probe STATIC)
target_sources(ce_probe PUBLIC FILE_SET CXX_MODULES FILES Probe.cppm)
target_compile_options(ce_probe PUBLIC -ffp-contract=off)

add_executable(main main.cpp)
target_link_libraries(main PRIVATE ce_probe)

enable_testing()
add_test(NAME ce_module_link_run COMMAND main)
