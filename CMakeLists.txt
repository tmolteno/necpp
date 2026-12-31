#####################################################################################
#
#   CMake build for nec2++ — replaces the hand-written Makefile.
#
#   Copyright (C) 2004-2025  Timothy C.A. Molteno
#
#   This program is free software; you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation; either version 2 of the License, or
#   (at your option) any later version.
#
#####################################################################################

cmake_minimum_required(VERSION 3.16)

project(necpp
    VERSION 2.3.6
    DESCRIPTION "NEC2++ antenna modelling library and tools"
    HOMEPAGE_URL "https://github.com/tmolteno/necpp"
    LANGUAGES CXX)

# --- C++ standard ----------------------------------------------------------
# C++17 is required by the codebase (structured bindings, etc.).
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Default to a Release-flavoured build when the caller did not pick one.
# Multi-config generators (Visual Studio, Xcode) choose per-config instead.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

# Position-independent code so the same objects can back the shared library
# and be linked into executables on platforms that require it.
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# Build date stamped into the version string written to config.h.
string(TIMESTAMP NECPP_BUILD_DATE "%Y-%m-%d")

# --- Options ---------------------------------------------------------------
option(NECPP_BUILD_TESTS    "Build the Catch2 unit tests"                  ON)
option(NECPP_BUILD_WASM     "Build the Emscripten/WASM target (needs emcc)" OFF)
option(NECPP_BUILD_DOCS     "Build the Doxygen documentation"              OFF)
option(NECPP_RUN_LDCONFIG   "Run ldconfig after install on Linux. Disable for staged installs (package builds)." ON)
option(BUILD_SHARED_LIBS    "Also build a shared libnecpp in addition to the static one" ON)
option(NECPP_ENABLE_LTO     "Enable link-time optimization (IPO) when supported" ON)
option(NECPP_NATIVE_ARCH    "Optimize for the build machine's CPU (-march=native). Not for distributable binaries." OFF)

# Link-time optimization lets hot cross-TU calls (e.g. the Sommerfeld
# integration kernels in c_evlcom.cpp) inline across object files.
if(NECPP_ENABLE_LTO AND NOT NECPP_BUILD_WASM)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT _necpp_ipo_ok OUTPUT _necpp_ipo_msg)
    if(_necpp_ipo_ok)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
    else()
        message(STATUS "IPO/LTO not supported: ${_necpp_ipo_msg}")
    endif()
endif()

# Optional CPU-specific optimization. Off by default so binaries stay
# portable; distributors should leave it off.
if(NECPP_NATIVE_ARCH)
    if(MSVC)
        add_compile_options(/arch:AVX2)
    else()
        add_compile_options(-march=native)
    endif()
endif()

# Bundled Eigen is always used; there is no external-Eigen path.
set(NECPP_EIGEN_DIR ${CMAKE_CURRENT_SOURCE_DIR}/src/eigen)

# The codebase uses standard C functions (strncpy, fopen, sprintf, ...) that
# are intentionally safe in their call sites here. MSVC deprecates them in
# favor of the _s variants; silence the C4996 noise project-wide on MSVC.
if(MSVC)
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS)
endif()

# Generate config.h from the template. Output lives in ${CMAKE_BINARY_DIR}
# and is put on the include path by every target that needs it.
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/src/config.h.in
    ${CMAKE_BINARY_DIR}/config.h
    @ONLY)

add_subdirectory(src)

if(NECPP_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# --- Doxygen documentation ---------------------------------------------------
# Opt-in via -DNECPP_BUILD_DOCS=ON (requires Doxygen on PATH). The Doxyfile at
# the repo root uses relative paths (INPUT/OUTPUT_DIRECTORY), so run it from
# the source root. Not part of the default build: invoke explicitly with
#   cmake --build build --target docs
if(NECPP_BUILD_DOCS)
    find_package(Doxygen REQUIRED)
    add_custom_target(docs
        COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_SOURCE_DIR}/Doxyfile
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        COMMENT "Generating Doxygen documentation"
        VERBATIM)
endif()

# --- Refresh the dynamic linker cache after install ------------------------
# On Linux, a freshly installed libnecpp.so is invisible to the loader until
# /etc/ld.so.cache is rebuilt. CMake's install step does not do this itself,
# which is why `nec2++` fails with "cannot open shared object file" right
# after `sudo cmake --install`. Running ldconfig here fixes that for the
# common case (prefix under /usr/local, install run as root). It is a no-op
# elsewhere and degrades gracefully if the caller lacks privileges.
#
# Skipped when:
#   - NECPP_RUN_LDCONFIG=OFF (e.g. packagers who install into a staging
#     directory and run ldconfig themselves when the package is installed), or
#   - the DESTDIR environment variable is set, which signals a staged install
#     (makepkg, debhelper, etc.) where touching the host linker cache is wrong.
# Note: the option check lives here at configure time — cache variables set by
# option() are NOT visible inside install(CODE) at install time, so testing
# NECPP_RUN_LDCONFIG in the script below would always evaluate false.
if(BUILD_SHARED_LIBS AND NECPP_RUN_LDCONFIG)
    install(CODE "
        if(UNIX AND NOT APPLE AND NOT DEFINED ENV{DESTDIR})
            execute_process(
                COMMAND \"\${CMAKE_COMMAND}\" -E echo
                \"-- Refreshing dynamic linker cache (ldconfig)...\")
            execute_process(
                COMMAND ldconfig
                RESULT_VARIABLE _necpp_ldconfig_result)
            if(NOT _necpp_ldconfig_result EQUAL 0)
                message(WARNING
                    \"ldconfig exited with code \${_necpp_ldconfig_result}. \"
                    \"Run 'sudo ldconfig' manually so libnecpp.so can be found at runtime.\")
            endif()
        endif()")
endif()

# --- pkg-config file -------------------------------------------------------
# Generated alongside the build so downstream users of `pkg-config --cflags
# --libs necpp` have a path to query. Installed by src/CMakeLists.txt.
include(InstallRequiredSystemLibraries)

# --- CPack -----------------------------------------------------------------
# Replaces the stale debian/ packaging. Produces .deb, .rpm, and .tar.xz.
include(CPackComponent)

set(CPACK_PACKAGE_NAME              "necpp")
set(CPACK_PACKAGE_VENDOR            "Timothy C.A. Molteno")
set(CPACK_PACKAGE_CONTACT           "tim@molteno.net")
set(CPACK_PACKAGE_DESCRIPTION_SUMMARY "NEC2++ antenna modelling system")
set(CPACK_PACKAGE_DESCRIPTION       "NEC2++ (Numerical Electromagnetics Code) is software for modelling antennas using the Method of Moments. It is a complete rewrite of the original NEC-2 FORTRAN software developed by Lawrence Livermore Laboratories.")
set(CPACK_PACKAGE_HOMEPAGE_URL      "https://github.com/tmolteno/necpp")
set(CPACK_RESOURCE_FILE_LICENSE     ${CMAKE_CURRENT_SOURCE_DIR}/COPYING)
set(CPACK_PACKAGE_VERSION_MAJOR     ${PROJECT_VERSION_MAJOR})
set(CPACK_PACKAGE_VERSION_MINOR     ${PROJECT_VERSION_MINOR})
set(CPACK_PACKAGE_VERSION_PATCH     ${PROJECT_VERSION_PATCH})
set(CPACK_PACKAGE_VERSION           ${PROJECT_VERSION})

# Split the install into runtime (lib), development (headers), and CLI
# components so packagers can ship libnecpp / necpp-dev / necpp separately.
# Note: no GROUP here — putting components in a GROUP makes CPack merge them
# into a single group-named package on DEB/RPM, which defeats the split.
cpack_add_component(Runtime
    DISPLAY_NAME "nec2++ runtime library"
    DESCRIPTION  "Shared library libnecpp.so for running programs built against nec2++.")
cpack_add_component(Development
    DISPLAY_NAME "development files"
    DESCRIPTION  "Static library, headers, pkg-config and CMake package files for compiling applications against nec2++.")
cpack_add_component(CLI
    DISPLAY_NAME "nec2++ command-line tools"
    DESCRIPTION  "The nec2++ and nec2diff command-line programs.")

# Debian-specific knobs.
set(CPACK_DEBIAN_PACKAGE_MAINTAINER   ${CPACK_PACKAGE_CONTACT})
set(CPACK_DEBIAN_RUNTIME_PACKAGE_NAME "libnecpp${PROJECT_VERSION_MAJOR}")
set(CPACK_DEBIAN_DEVELOPMENT_PACKAGE_NAME "libnecpp-dev")
set(CPACK_DEBIAN_CLI_PACKAGE_NAME     "necpp")
set(CPACK_DEB_COMPONENT_INSTALL       ON)

# RPM-specific knobs.
set(CPACK_RPM_PACKAGE_LICENSE         "GPL-2.0-or-later")
set(CPACK_RPM_RUNTIME_PACKAGE_NAME    "libnecpp${PROJECT_VERSION_MAJOR}")
set(CPACK_RPM_DEVELOPMENT_PACKAGE_NAME "libnecpp-devel")
set(CPACK_RPM_CLI_PACKAGE_NAME        "necpp")
set(CPACK_RPM_COMPONENT_INSTALL       ON)

include(CPack)
