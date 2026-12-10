cmake_minimum_required(VERSION 3.16)
project(MADDY LANGUAGES C CXX)

# MADDY - Microtubule Assembly and Disassembly DYnamics
#
#   macOS (Apple silicon): Metal GPU backend + CPU reference backend
#   NVIDIA/Linux:           optional native CUDA backend + CPU reference
#   other platforms:       CPU reference backend only

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

option(MADDY_WITH_METAL "Build the Metal backend" ${APPLE})
option(MADDY_WITH_CUDA "Build the native NVIDIA CUDA backend" OFF)
option(MADDY_CUDA_FAST_MATH "Use CUDA fast math (validate before production)" ON)
option(MADDY_CUDA_OPTIMIZED_MATH "Use compact Euler gradients and squared LJ distances" ON)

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

if(MADDY_WITH_CUDA)
  enable_language(CUDA)
  set(CMAKE_CUDA_STANDARD 17)
  set(CMAKE_CUDA_STANDARD_REQUIRED ON)
  list(APPEND MADDY_SOURCES src/backend/cuda/cuda_backend.cu)
endif()

add_executable(maddy ${MADDY_SOURCES})
target_include_directories(maddy PRIVATE src)
target_compile_options(maddy PRIVATE $<$<COMPILE_LANGUAGE:C,CXX,OBJCXX>:-Wall;-Wno-unused-result>)

if(MADDY_WITH_CUDA)
  target_compile_definitions(maddy PRIVATE MADDY_WITH_CUDA)
  if(MADDY_CUDA_OPTIMIZED_MATH)
    target_compile_definitions(maddy PRIVATE MADDY_CUDA_OPTIMIZED_MATH)
  endif()
  target_compile_options(maddy PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--expt-relaxed-constexpr;-lineinfo;-Xptxas=-v>)
  if(MADDY_CUDA_FAST_MATH)
    target_compile_options(maddy PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:--use_fast_math>)
  endif()
endif()

if(MADDY_WITH_METAL)
  target_compile_definitions(maddy PRIVATE MADDY_WITH_METAL)
  target_include_directories(maddy PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/generated)
  set_source_files_properties(src/backend/metal/metal_backend.mm PROPERTIES COMPILE_FLAGS "-fobjc-arc")
  target_link_libraries(maddy PRIVATE "-framework Metal" "-framework Foundation")
endif()
