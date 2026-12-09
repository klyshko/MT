#!/bin/sh
# Concatenates the shared physics header and the Metal kernels into one C++ raw string, so the
# binary can compile its shaders at runtime without the Xcode Metal toolchain.
# usage: embed_metal.sh <maddy_physics.h> <maddy_kernels.metal> <output.inc>
set -e
{
    printf 'static const char* kMaddyMetalSource = R"MADDYSRC('
    grep -v '#pragma once' "$1"
    grep -v '#include "physics/maddy_physics.h"' "$2"
    printf ')MADDYSRC";\n'
} > "$3"
