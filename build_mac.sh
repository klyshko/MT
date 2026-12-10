#!/bin/sh
# Builds MADDY on macOS without CMake (needs only the Xcode Command Line Tools):
#     ./build_mac.sh            -> build/maddy  (Metal + CPU backends)
# With CMake instead:  cmake -B build && cmake --build build -j
set -e
cd "$(dirname "$0")"
mkdir -p build/generated
sh cmake/embed_metal.sh src/physics/maddy_physics.h src/backend/metal/maddy_kernels.metal \
    build/generated/metal_source.inc

CXXFLAGS="-std=c++17 -O2 -Wall -Wno-unused-result -Isrc -Ibuild/generated -DMADDY_WITH_METAL"
SOURCES="src/main.cpp src/core/parameters.cpp src/core/topology.cpp src/io/dcdio.cpp \
src/io/pdbio.cpp src/io/xyzio.cpp src/io/trajectory.cpp src/sim/simulation.cpp \
src/sim/observables.cpp src/sim/lattice_graph.cpp src/backend/backend.cpp src/backend/cpu/cpu_backend.cpp \
src/util/configreader.cpp src/util/error.cpp src/util/timer.cpp"

OBJS=""
for s in $SOURCES; do
    o="build/$(basename "$s" .cpp).o"
    clang++ $CXXFLAGS -c "$s" -o "$o"
    OBJS="$OBJS $o"
done
clang++ $CXXFLAGS -fobjc-arc -c src/backend/metal/metal_backend.mm -o build/metal_backend.o
clang++ $OBJS build/metal_backend.o -framework Metal -framework Foundation -o build/maddy
echo "Built build/maddy"
