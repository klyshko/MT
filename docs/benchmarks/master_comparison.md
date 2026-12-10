# CUDA performance relative to master

Baseline: `master` at `e5cbb9cddd20881ce893753b8d85cad85cfb3dbb`, fetched December 10,
2026. Compared revisions are `a80b7a7` and `925812b`; full hashes and individual timings
are recorded in [the raw report](raw/master_comparison.json). The README table uses medians.

## Common benchmark

- One RTX PRO 6000 Blackwell Server Edition allocation for all three revisions.
- CUDA 12.8.1, Release builds, fast math, compute-90 PTX compiled by the NVIDIA driver.
- 64 independent replicas, 1,014 beads each, identical flared paper structure and force field.
- 10,000 steps per run, dt = 200 ps, output every 2,000 steps, seed 1234567.
- Hydrolysis, dynamic assembly bonds, LJ repulsion and geometric tube-length measurements on.
- `on_tube=geometry`, energy/force/state/lattice-file output off, no constant concentration or HDI.
- Three runs per revision, rotating execution order, fresh local output directories.
- An untimed 1,000-step master smoke test precedes the measurements to warm its driver code cache.
- Every saved position/angle DCD checked for 1,014 atoms, five frames and finite values.

Master has a fixed `Parameters::zs[100]` array indexed by replica number. An attempted
188-replica run overflowed it and crashed. The common batch of 64 stays within that limit;
master's simulation kernels and allocation limits are not patched for this comparison.
The separately measured 188-replica optimized preset is not used as the denominator or
numerator of the README speedup calculations.

The legacy CMake build is replaced by a small modern build wrapper, enabling MORSE and CUDA,
separable compilation and fast math. The only source patch adds `std::chrono::steady_clock`
around the original integration loop and a final `cudaDeviceSynchronize()` before reading
the timer. This patch is included in the raw report. Kernel code is unchanged. Master's
original `clock()` timer measures CPU time and is unsuitable for the GPU wall-time comparison.
The optimized revisions use their existing simulation wall timer. All timings include loop
output and hydrolysis, excluding process startup, GPU initialization and image compilation.

Master's `src/Cuda.h::cudaProcessErrorImpl` calls `cudaDeviceSynchronize()` after each
checked CUDA operation. The force and integration launches each invoke this check every
step, adding repeated host/device round trips. The optimized backend batches up to 1,000
steps per launch on an asynchronous stream. This is a major structural difference behind
the large cumulative gain; the benchmark does not isolate its contribution from the other
optimizations. Its magnitude is specific to this Modal GPU/CPU allocation.

Speedup is `median_steps_per_second / master_median_steps_per_second`; improvement is
`100 * (speedup - 1)`. Replica-steps/s additionally multiplies by the common replica count.
This is a short, frequent-output benchmark: its optimized rates should not be compared directly
with the two-million-step, stride-250,000 production-preset rates in the other results tables.
The first optimized revision includes the intervening Metal-port/refactoring changes as well
as its native CUDA kernels, so its gain over master is cumulative rather than an isolated
measurement of one source edit. The original and ported hydrolysis random streams differ;
this is a throughput comparison, not a claim that master and the port produce identical
stochastic trajectories. Graph-based membership remains the normal paper-run preset.

## Reproduce

Use the project Python environment with Modal configured and the three commits present locally:

```bash
build/modal-venv/bin/modal run tools/modal/compare_commits.py
```

The harness archives pinned Git revisions and pinned benchmark fixtures without copying
credentials, Git metadata, local runs or environments. It checks billing against the authorized
$30 budget with a $2 allowance before allocating a bounded GPU function. Results are written
to `build/modal_results/master_comparison.json`.

## Correctness tests rerun

The [17-case CPU/CUDA suite](raw/master_comparison_validation.json) passed on the current implementation, including assembly,
disassembly, static bonds, LJ variants, hydrolysis off, nonzero barriers, walls, odd strides,
larger tubes and high replica counts. Maximum saved-frame position and angle errors were
0.0001831 nm and 0.00002051 rad. The five DCD comparison guard tests and the 300-step
CPU/Metal regression also passed. These short trajectory checks use the ported CPU backend
as the reference, independently of the historical-master performance benchmark.
