# CUDA shared-state optimization, December 10, 2026

Workload: paper disassembly, 1,014 beads per replica, dt=200 ps, identical force field,
hydrolysis and contact graph, output every 250,000 steps. RTX PRO 6000 uses driver-JIT
compute-90 PTX. Simulation timers exclude process/container startup.

## Why the original cache was insufficient

The original kernel cached positions/quaternions but still loaded complete coordinates for
bonded forces from global memory and wrote coordinates globally every step. Cache hit rate
alone hid the cost: L2 hit rate was 99.96%, but L2 throughput reached 75.60% of peak.
The retained implementation keeps six packed coordinate/angle arrays in shared memory for
forces, neighbor searches, and integration, then writes them globally once per batch.
It uses 24,336 bytes for this structure, versus 32,448 bytes for the original partial cache.

| Nsight Compute metric | Original cache=2 | New default cache=6 |
|---|---:|---:|
| 1,000-step kernel duration | 12.471 ms | 9.002 ms |
| L2 throughput / peak | 75.60% | 37.46% |
| DRAM throughput / peak | 0.20% | 0.28% |
| Compute throughput / peak | 44.68% | 63.55% |
| Registers per thread | 64 | 64 |

Profiler replay timings are separate from end-to-end benchmarks. Raw reports:
[before](raw/cuda_cache_profile_before.json), [after](raw/cuda_cache_profile_after.json).
`tools/modal/profile_cuda.py --cache 2` or `--cache 6` reproduces the counter collection
through Modal's CLI; run it from the immutable allowlisted snapshot produced by
`tools/modal/snapshot.py`. It allocates one bounded GPU function, with a 180-second timeout.

## Measured alternatives

One-million-step sweeps, 188 replicas, same production output stride:

| Cache layout | Steps/s per replica | Million replica-steps/s |
|---|---:|---:|
| Original positions/quaternions (2) | 82,688 | 15.55 |
| Packed positions/quaternions (3) | 87,526 | 16.45 |
| Full shared force reads, global integration (4) | 88,431 | 16.63 |
| Full shared stepping, quaternions (5) | 112,060 | 21.07 |
| Full shared stepping, Euler angles (6) | 113,130 | 21.27 |
| Full shared stepping, rotation matrices (7) | 112,346 | 21.12 |

The last two variants and a repeat of (5) were measured in the next sweep. Differences
around 1% should not be treated as universal rankings. The default (6) also uses less shared
memory than (5) and (7). At eight replicas, the same sweep improved from about 86,300 to
112,600 steps/s. These are short fresh-geometry benchmarks, not long-time physical validation.

## Repeated confirmation and batch recommendation

Alternating original/new runs in the same GPU allocation, three runs of 2,000,000 steps
per variant, gave median **82,895 → 114,080 steps/s**, a **37.6% improvement**.
At 188 replicas that is **21.45 million replica-steps/s**.
[Raw paired results](raw/20261210_122339_735105_RTX-PRO-6000_tune.json). An independent three-run release benchmark
measured 113,492 steps/s, consistent within normal placement/clock variation.

Doubling to 376 replicas measured 57,306 steps/s, or 21.55 million replica-steps/s,
less than 1% above the 188-replica confirmation median while roughly halving each
trajectory's advancement rate. **188 replicas remains the recommended batch.**
L40S at 142 replicas measured a three-run median of 114,146 steps/s (16.21 million
replica-steps/s), retaining the lower estimated cost per step. Other GPU rows in the
[hardware comparison](cuda_results.md) retain their earlier partial-cache baseline.

## Correctness

All 18 CPU/CUDA cases passed, including energy output, exact nucleotide states, reservoir
insertion, partial batches, odd strides, larger tubes, and high replica counts. Maximum
saved-frame differences were 0.0001831 nm and 0.00002051 rad. CUDA memcheck, racecheck, and
synccheck passed for the fused default, graph path, and a 1,560-bead tube with multiple
particles per thread. The CPU/Metal regression and all five DCD comparison guards passed.
Long benchmark trajectories remained finite; stochastic long-time equivalence is not proven
by short trajectory comparisons.
