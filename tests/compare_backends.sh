#!/bin/sh
# Runs the disassembly and assembly examples for a few hundred steps with the CPU and the Metal
# backends from the same seed and compares the trajectories frame by frame. Both backends run
# the same kernel code (src/physics/maddy_physics.h); differences should stay at float
# round-off (~1e-4 nm or below) for the first hundreds of steps, after which the stochastic
# trajectories slowly decorrelate.
#
# usage: tests/compare_backends.sh [steps]      (run from the repository root, after building)
set -e
STEPS=${1:-300}
ROOT=$(cd "$(dirname "$0")/.." && pwd)
BIN=$ROOT/build/maddy
for ex in disassembly assembly; do
    for be in ${BACKENDS:-cpu metal}; do
        out=$ROOT/build/test_$ex/$be
        rm -rf "$out" && mkdir -p "$out"
        (cd "$ROOT/examples/$ex" && "$BIN" config.conf backend=$be steps=$STEPS stride=10 runnum=1 \
            dcd_xyz=$out/traj_\<run\>.dcd dcd_ang=$out/traj_\<run\>.dcd_ang > "$out/log.txt" 2>&1) \
            || { echo "$ex/$be FAILED, see $out/log.txt"; tail -20 "$out/log.txt"; exit 1; }
        grep "Finished" "$out/log.txt" | sed "s/^/$ex\/$be: /"
    done
    echo "== $ex: positions =="
    python3 "$ROOT/tests/compare_dcd.py" "$ROOT/build/test_$ex/cpu/traj_0.dcd" "$ROOT/build/test_$ex/metal/traj_0.dcd" --every 5 | tail -3
    echo "== $ex: angles =="
    python3 "$ROOT/tests/compare_dcd.py" "$ROOT/build/test_$ex/cpu/traj_0.dcd_ang" "$ROOT/build/test_$ex/metal/traj_0.dcd_ang" --every 5 | tail -1
done
