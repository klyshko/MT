#!/bin/sh
# One-shot macOS check: build, compare CPU vs Metal trajectories, quick speed test.
# usage (from the repository root):  tests/mac_check.sh
# Everything is also written to build/mac_check.log.
ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"
mkdir -p build
{
    echo "== system =="; sw_vers 2>/dev/null; uname -m; clang++ --version | head -1
    echo "== build =="
    ./build_mac.sh || { echo "BUILD FAILED"; exit 1; }
    echo "== CPU vs Metal, 300 steps =="
    sh tests/compare_backends.sh 300 || { echo "COMPARISON FAILED"; exit 1; }
    echo "== speed: disassembly example, 4 trajectories, 5000 steps =="
    for be in cpu metal; do
        (cd examples/disassembly && "$ROOT/build/maddy" config.conf backend=$be steps=5000 \
            stride=5000 dcd_xyz="$ROOT/build/speed_$be/t_<run>.dcd" \
            dcd_ang="$ROOT/build/speed_$be/t_<run>.dcd_ang" | grep -E "Metal device|Finished" \
            | sed "s/^/$be: /")
    done
    echo "== done =="
} 2>&1 | tee build/mac_check.log
