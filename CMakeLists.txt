cmake_minimum_required(VERSION 3.16)
project(MADDY LANGUAGES C CXX)

# MADDY - Microtubule Assembly and Disassembly DYnamics
#
#   macOS (Apple silicon): Metal GPU backend + CPU reference backend
#   other platforms:       CPU reference backend only

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(MADDY_WITH_METAL "Build the Metal backend" ${APPLE})

set(MADDY_SOURCES
  src/main.cpp
  src/core/parameters.cpp
  src/core/topology.cpp
  src/io/dcdio.cpp
  src/io/pdbio.cpp
  src/io/xyzio.cpp
  src/io/trajectory.cpp
  src/sim/simulation.cpp
  src/sim/observables.cpp
  src/sim/lattice_graph.cpp
  src/backend/backend.cpp
  src/backend/cpu/cpu_backend.cpp
  src/util/configreader.cpp
  src/util/error.cpp
  src/util/timer.cpp
)

if(MADDY_WITH_METAL)
  enable_language(OBJCXX)
  set(METAL_INC ${CMAKE_CURRENT_BINARY_DIR}/generated/metal_source.inc)
  add_custom_command(
    OUTPUT ${METAL_INC}
    COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}/generated
    COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/cmake/embed_metal.sh
            ${CMAKE_CURRENT_SOURCE_DIR}/src/physics/maddy_physics.h
            ${CMAKE_CURRENT_SOURCE_DIR}/src/backend/metal/maddy_kernels.metal
            ${METAL_INC}
    DEPENDS src/physics/maddy_physics.h src/backend/metal/maddy_kernels.metal cmake/embed_metal.sh
    COMMENT "Embedding Metal shader source")
  list(APPEND MADDY_SOURCES src/backend/metal/metal_backend.mm ${METAL_INC})
endif()

add_executable(maddy ${MADDY_SOURCES})
target_include_directories(maddy PRIVATE src)
target_compile_options(maddy PRIVATE -Wall -Wno-unused-result)

if(MADDY_WITH_METAL)
  target_compile_definitions(maddy PRIVATE MADDY_WITH_METAL)
  target_include_directories(maddy PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/generated)
  set_source_files_properties(src/backend/metal/metal_backend.mm PROPERTIES COMPILE_FLAGS "-fobjc-arc")
  target_link_libraries(maddy PRIVATE "-framework Metal" "-framework Foundation")
endif()
