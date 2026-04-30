cmake_minimum_required(VERSION 3.20)
project(LevelSet LANGUAGES CXX C)

# Enable testing for regression tests
enable_testing()

# Require C++17 (AMReX supports C++17+)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

set(AMREX_SUBMODULE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/external/amrex")
option(LEVELSET_USE_VENDORED_AMREX "Prefer building the vendored AMReX submodule" ON)
option(LEVELSET_DIM_2D "Build for 2D instead of 3D" OFF)
option(LEVELSET_ENABLE_EB "Enable AMReX Embedded Boundary support" OFF)
option(LEVELSET_BUILD_DOCS "Build Sphinx documentation" OFF)
option(wildfire_levelset_PYTHON "Build Python bindings (pybind11 + pyAMReX)" OFF)

# Python binding dependencies (only used when wildfire_levelset_PYTHON=ON)
set(wildfire_levelset_pyamrex_src "" CACHE PATH
    "Local path to pyAMReX source directory (preferred if set)")
option(wildfire_levelset_pyamrex_internal "Download & build pyAMReX" ON)
set(wildfire_levelset_pyamrex_repo "https://github.com/AMReX-Codes/pyamrex.git"
    CACHE STRING
    "Repository URI to pull and build pyAMReX from if(wildfire_levelset_pyamrex_internal)")
set(wildfire_levelset_pyamrex_branch "development"
    CACHE STRING
    "Repository branch for wildfire_levelset_pyamrex_repo if(wildfire_levelset_pyamrex_internal)")

set(wildfire_levelset_pybind11_src "" CACHE PATH
    "Local path to pybind11 source directory (preferred if set)")
option(wildfire_levelset_pybind11_internal "Download & build pybind11" ON)
set(wildfire_levelset_pybind11_repo "https://github.com/pybind/pybind11.git"
    CACHE STRING
    "Repository URI to pull and build pybind11 from if(wildfire_levelset_pybind11_internal)")
set(wildfire_levelset_pybind11_branch "v3.0.4"
    CACHE STRING
    "Repository branch for wildfire_levelset_pybind11_repo if(wildfire_levelset_pybind11_internal)")

if(LEVELSET_USE_VENDORED_AMREX AND EXISTS "${AMREX_SUBMODULE_DIR}/CMakeLists.txt")
  message(STATUS "Using vendored AMReX from ${AMREX_SUBMODULE_DIR}")

  # Make AMReX CMake helper modules (e.g., AMReXBuildInfo.cmake) discoverable
  # for downstream subprojects such as pyAMReX.
  list(APPEND CMAKE_MODULE_PATH "${AMREX_SUBMODULE_DIR}/Tools/CMake")

  if(LEVELSET_DIM_2D)
    set(AMReX_SPACEDIM "2" CACHE STRING "AMReX spatial dimensions for wildfire_levelset" FORCE)
    message(STATUS "Building for 2D (AMReX_SPACEDIM=2)")
  else()
    set(AMReX_SPACEDIM "3" CACHE STRING "AMReX spatial dimensions for wildfire_levelset" FORCE)
    message(STATUS "Building for 3D (AMReX_SPACEDIM=3)")
  endif()
  set(AMReX_MPI OFF CACHE BOOL "Build AMReX without MPI" FORCE)
  set(AMReX_OMP OFF CACHE BOOL "Build AMReX without OpenMP" FORCE)
  set(AMReX_GPU_BACKEND NONE CACHE STRING "Build AMReX without a GPU backend" FORCE)
  set(AMReX_FORTRAN OFF CACHE BOOL "Build AMReX without Fortran" FORCE)
  set(AMReX_AMRLEVEL OFF CACHE BOOL "Build AMReX without AmrLevel support" FORCE)
  set(AMReX_LINEAR_SOLVERS OFF CACHE BOOL "Build AMReX without linear solvers" FORCE)
  # pyAMReX requires particle support; enable it when building Python bindings
  if(wildfire_levelset_PYTHON)
    set(AMReX_PARTICLES ON CACHE BOOL "Build AMReX with particle support (required by pyAMReX)" FORCE)
  else()
    set(AMReX_PARTICLES OFF CACHE BOOL "Build AMReX without particle support" FORCE)
  endif()
  set(AMReX_INSTALL OFF CACHE BOOL "Disable AMReX install rules when used as a subproject" FORCE)
  if(LEVELSET_ENABLE_EB)
    set(AMReX_EB ON CACHE BOOL "Enable AMReX Embedded Boundary support" FORCE)
    message(STATUS "Embedded Boundary support enabled")
  else()
    set(AMReX_EB OFF CACHE BOOL "Disable AMReX Embedded Boundary support" FORCE)
  endif()

  add_subdirectory("${AMREX_SUBMODULE_DIR}" "${CMAKE_CURRENT_BINARY_DIR}/external/amrex")
else()
  if(LEVELSET_USE_VENDORED_AMREX)
    message(STATUS "Vendored AMReX submodule not found at ${AMREX_SUBMODULE_DIR}; trying find_package(AMReX)")
  endif()

  find_package(AMReX QUIET CONFIG)

  if(AMReX_FOUND)
    message(STATUS "Using externally installed AMReX from ${AMReX_DIR}")
  else()
    message(FATAL_ERROR
      "AMReX was not found.\n"
      "Expected vendored submodule at: ${AMREX_SUBMODULE_DIR}\n"
      "Run `git submodule update --init --recursive` from the repository root, or configure with an installed AMReX via -DAMReX_DIR=/path/to/lib/cmake/AMReX."
    )
  endif()
endif()

add_library(wildfire_core
            src/levelset_driver.cpp
            src/parse_inputs.cpp)
target_link_libraries(wildfire_core PUBLIC AMReX::amrex)

add_executable(levelset src/main.cpp)
target_link_libraries(levelset PRIVATE wildfire_core)

# Recommended warnings
if (MSVC)
  target_compile_options(levelset PRIVATE /W4)
else()
  target_compile_options(levelset PRIVATE -Wall -Wextra -Wpedantic)
endif()

# Python bindings (pybind11 + pyAMReX), enabled via -Dwildfire_levelset_PYTHON=ON
if(wildfire_levelset_PYTHON)
  find_package(Python 3.8 COMPONENTS Interpreter Development.Module REQUIRED)

  # pybind11 ----------------------------------------------------------------
  if(wildfire_levelset_pybind11_src)
    message(STATUS "Compiling local pybind11 from ${wildfire_levelset_pybind11_src}")
    set(PYBIND11_FINDPYTHON ON)
    add_subdirectory(${wildfire_levelset_pybind11_src} _deps/localpybind11-build/)
  elseif(wildfire_levelset_pybind11_internal)
    message(STATUS "Downloading pybind11 from ${wildfire_levelset_pybind11_repo} (${wildfire_levelset_pybind11_branch})")
    include(FetchContent)
    set(PYBIND11_FINDPYTHON ON)
    set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
    FetchContent_Declare(fetchedpybind11
      GIT_REPOSITORY ${wildfire_levelset_pybind11_repo}
      GIT_TAG        ${wildfire_levelset_pybind11_branch}
      BUILD_IN_SOURCE 0
    )
    FetchContent_MakeAvailable(fetchedpybind11)
    mark_as_advanced(FETCHCONTENT_BASE_DIR)
    mark_as_advanced(FETCHCONTENT_FULLY_DISCONNECTED)
    mark_as_advanced(FETCHCONTENT_QUIET)
    mark_as_advanced(FETCHCONTENT_SOURCE_DIR_FETCHEDpybind11)
    mark_as_advanced(FETCHCONTENT_UPDATES_DISCONNECTED)
    mark_as_advanced(FETCHCONTENT_UPDATES_DISCONNECTED_FETCHEDpybind11)
  else()
    find_package(pybind11 3.0 CONFIG REQUIRED)
    message(STATUS "pybind11: Found version '${pybind11_VERSION}'")
  endif()

  # pyAMReX -----------------------------------------------------------------
  # Reuse the already-configured vendored AMReX so pyAMReX shares the same build
  # pyAMReX install/export targets are disabled in this superbuild to avoid
  # export-set conflicts with the parent project.
  set(pyAMReX_INSTALL OFF CACHE BOOL "Enable install targets for pyAMReX" FORCE)
  if(wildfire_levelset_pyamrex_src)
    message(STATUS "Compiling local pyAMReX from ${wildfire_levelset_pyamrex_src}")
    set(pyAMReX_amrex_internal OFF CACHE BOOL "Download & build AMReX" FORCE)
    set(pyAMReX_amrex_src ${AMREX_SUBMODULE_DIR} CACHE PATH
        "Local path to AMReX source directory (preferred if set)" FORCE)
    set(pyAMReX_BUILD_TESTING OFF CACHE BOOL "Run the pyAMReX tests" FORCE)
    add_subdirectory(${wildfire_levelset_pyamrex_src} _deps/localpyamrex-build/)
  elseif(wildfire_levelset_pyamrex_internal)
    message(STATUS "Downloading pyAMReX from ${wildfire_levelset_pyamrex_repo} (${wildfire_levelset_pyamrex_branch})")
    include(FetchContent)
    # Point pyAMReX at our vendored AMReX instead of downloading its own copy
    set(pyAMReX_amrex_internal OFF CACHE BOOL "Download & build AMReX" FORCE)
    set(pyAMReX_amrex_src ${AMREX_SUBMODULE_DIR} CACHE PATH
        "Local path to AMReX source directory (preferred if set)" FORCE)
    set(pyAMReX_BUILD_TESTING OFF CACHE BOOL "Run the pyAMReX tests" FORCE)
    set(CMAKE_POLICY_DEFAULT_CMP0077 NEW)
    FetchContent_Declare(fetchedpyamrex
      GIT_REPOSITORY ${wildfire_levelset_pyamrex_repo}
      GIT_TAG        ${wildfire_levelset_pyamrex_branch}
      BUILD_IN_SOURCE 0
    )
    FetchContent_MakeAvailable(fetchedpyamrex)
    mark_as_advanced(FETCHCONTENT_BASE_DIR)
    mark_as_advanced(FETCHCONTENT_FULLY_DISCONNECTED)
    mark_as_advanced(FETCHCONTENT_QUIET)
    mark_as_advanced(FETCHCONTENT_SOURCE_DIR_FETCHEDpyamrex)
    mark_as_advanced(FETCHCONTENT_UPDATES_DISCONNECTED)
    mark_as_advanced(FETCHCONTENT_UPDATES_DISCONNECTED_FETCHEDpyamrex)
  else()
    find_package(pyAMReX CONFIG REQUIRED)
    message(STATUS "pyAMReX: Found version '${pyAMReX_VERSION}'")
  endif()

  # pywildfire Python module ------------------------------------------------
  add_library(pywildfire MODULE src/Python/pywildfire.cpp)
  target_link_libraries(pywildfire PUBLIC wildfire_core)
  target_link_libraries(pywildfire PRIVATE pybind11::module pybind11::windows_extras)

  set_target_properties(pywildfire PROPERTIES
    CXX_VISIBILITY_PRESET "hidden"
    LIBRARY_OUTPUT_NAME   pywildfire
    ARCHIVE_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/pywildfire
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/pywildfire
    RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/pywildfire
  )

  pybind11_extension(pywildfire)
  if(NOT MSVC AND NOT ${CMAKE_BUILD_TYPE} MATCHES Debug|RelWithDebInfo)
    pybind11_strip(pywildfire)
  endif()

  message(STATUS "wildfire_levelset: Python bindings enabled (pywildfire module)")
endif()

# Add regression test subdirectory
add_subdirectory(regtest)

# Add documentation build target
if(LEVELSET_BUILD_DOCS)
  find_package(Python3 COMPONENTS Interpreter)
  if(Python3_FOUND)
    find_program(SPHINX_EXECUTABLE
                 NAMES sphinx-build
                 DOC "Path to sphinx-build executable")
    
    if(SPHINX_EXECUTABLE)
      set(SPHINX_SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/docs)
      set(SPHINX_BUILD ${CMAKE_CURRENT_BINARY_DIR}/docs)
      
      add_custom_target(docs
        COMMAND ${SPHINX_EXECUTABLE} -b html
                ${SPHINX_SOURCE} ${SPHINX_BUILD}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        COMMENT "Generating documentation with Sphinx"
        VERBATIM)
      
      message(STATUS "Documentation build target 'docs' configured")
      message(STATUS "  Build with: cmake --build build --target docs")
      message(STATUS "  Output: ${SPHINX_BUILD}/index.html")
    else()
      message(WARNING "sphinx-build not found. Install with: pip install -r docs/requirements.txt")
    endif()
  else()
    message(WARNING "Python3 not found. Documentation build disabled.")
  endif()
endif()
