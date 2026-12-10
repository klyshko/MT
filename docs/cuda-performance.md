# Native CUDA backend and measured performance

This branch builds native CUDA C++ kernels with NVCC. It does not call Metal, PyTorch, CuPy,
or a translation layer on NVIDIA GPUs. CPU and Metal remain available as reference backends.

## Recommendation

For maximum measured aggregate throughput, use **RTX PRO 6000 Blackwell Server Edition with
188 independent replicas per GPU** for the 1,014-bead paper disassembly workload. The supplied
`examples/disassembly_cuda/config.conf` uses that batch and the unchanged paper force field.

For lower cost per replica-step, use **L40S with 142 replicas**. Batches twice as large give
nearly the same aggregate throughput but double the time to advance each individual trajectory.
The CUDA backend chooses its internal launch configuration automatically; users do not need to
choose thread counts. A batch here means independent simulation replicas, not integration steps.

The measurements are specific to this workload and tested GPUs, not a claim of a universal
optimum for every molecule, GPU, or replica count. See [the measured comparison](benchmarks/cuda_results.md) and [raw data](benchmarks/cuda_summary.json).

## Build and run

Use Linux, an NVIDIA GPU, CUDA Toolkit 12.8 or later, and CMake 3.24 or later:

```bash
cmake -S . -B build-cuda -DMADDY_WITH_CUDA=ON -DMADDY_WITH_METAL=OFF \
    -DCMAKE_CUDA_ARCHITECTURES=90-virtual -DCMAKE_BUILD_TYPE=Release
cmake --build build-cuda -j
cd examples/disassembly_cuda
../../build-cuda/maddy config.conf
```

For L4/L40S use architecture 89, H100 use 90, and B200 use 100. The RTX preset deliberately
uses compute-90 PTX, which the NVIDIA driver compiles to native Blackwell machine code: it was
faster in these tests than CUDA 12.8 sm_120 SASS. This is standard CUDA driver compilation,
not a Metal translation layer. Architecture 120 is also supported for comparison. On L40S, override `runnum=142`. Other existing examples need `backend=cuda`.

The CUDA build is optional (`MADDY_WITH_CUDA=OFF` by default), so the original Mac build still
works. `MADDY_CUDA_FAST_MATH=OFF` disables CUDA fast math; `MADDY_CUDA_OPTIMIZED_MATH=OFF`
restores derivative-matrix gradients for experiments. A reference-physics comparison is
mandatory after changing either option; stochastic trajectories eventually decorrelate.

## Optimizations retained

- Keep device buffers, neighbor/bond lists, and RNG states resident between output frames.
  Use an asynchronous CUDA stream and pinned host mirrors for host analysis and reservoir edits.
- Advance up to 1,000 steps per kernel launch, with one independent block per trajectory.
  Keep owned-particle RNG states in registers. Keep all six coordinates/angles in packed shared
  arrays throughout a batch, including bonded forces, neighbor searches, and integration;
  write coordinates back to global memory once per batch. The paper input needs 24,336 bytes.
  Resource checks fall back to smaller caches when a full trajectory will not fit.
- Replace three live Euler derivative matrices with the equivalent torque projected onto the
  three Euler rotation axes. This reduces register pressure without changing the force field.
- Use squared distances for the LJ force/cutoff; compute a square root only for regularization.
- Skip barrier work when both configured barrier amplitudes are exactly zero. Nonzero barriers
  remain supported and tested.
- Use atomic displacement flags and block barriers for list rebuilds. The CUDA port fixes the
  concurrent non-atomic flag writes in the earlier Metal implementation.
- Increase the replica limit to 512 so the tested GPUs can run full-SM and multi-wave batches.

Launch-bounded kernels are selected automatically when register limits would otherwise force a
slower configuration; no user thread settings are required. CUDA Graph execution remains
selectable for experiments, but graphs were slower for this workload. A double-buffered single-barrier
experiment also passed trajectory validation but was slower and was removed from the delivered code.

Optional energy output uses accurate cosine in the bending energy: fast cosine inside
`B * (1 - cos(angle))` biased the small-angle energy sum even when trajectories matched closely.
This precision correction is confined to infrequent diagnostics; the stepping kernels stay FP32.

## Measurement method and validation

All production-style measurements use 1,014 beads per replica, the flared 39-dimer input,
`dt=200 ps`, the paper force field, graph-based tube membership, hydrolysis, and output every
250,000 steps (50 microseconds). Runs use fresh local container storage. Steps/s measures how
fast every replica advances together; **replica-steps/s = steps/s times replica count**.
The simulation timer excludes process/container startup. Reported costs estimate GPU, two CPU
cores, and 4 GiB RAM at the rates saved from Modal; storage, egress, and image build charges
are separate. Cloud placement, clocks, and evolving geometry can affect results.

Earlier tuning sweeps used output every 10,000 steps to compare variants. Those numbers include
more frequent CPU graph analysis and file output and must not be confused with production-stride
throughput. The repeated 188-replica release runs use 2,000,000 steps each. The benchmark runner
checks all saved trajectories for finite values; these are measurements, not production simulations.

Validation compares every saved frame, all replicas, exact nucleotide-state files, frame counts,
and the final PDB after partial batches. It covers growth/reservoir insertion, disassembly, both
paper setups, static bonds, LJ off/regularized, nonzero barriers, walls, odd strides, larger tubes,
and high replica counts. CPU/CUDA short-trajectory comparisons and CUDA Compute Sanitizer
memcheck, racecheck, and synccheck passed. CPU/Metal regression tests also passed on the M1.
Long runs were checked for finite output; this is not a long-time statistical-equivalence proof.
Hydrodynamic interactions and MPI remain unported, as in the Metal branch.

## Modal workflow and budget

Modal is installed in the ignored project environment `build/modal-venv` on this laptop.
To recreate it, use Python 3.12+:

```bash
python3.12 -m venv build/modal-venv
build/modal-venv/bin/pip install -r tools/modal/requirements.txt
# Configure the CLI through Modal's own authentication flow. Never commit tokens.
build/modal-venv/bin/modal token new
build/modal-venv/bin/python tools/modal/run_bench.py --mode release
```

`run_bench.py` uploads an immutable allowlisted source snapshot, not `.git`, `runs/`, build
artifacts, or account credentials. It copies results and logs back under `build/modal_results`
and `build/modal_runs`. Editing the workspace does not invalidate an in-progress image build.
It checks current usage against a configurable $30 budget before each command, reserving a
conservative allowance for its bounded function calls. This is a client-side estimate, not a
workspace-wide billing limit; concurrent jobs and delayed billing must also be monitored.
GPU calls have a 900-second timeout, a 120-second startup timeout, one container, no retries,
and a 2-second idle window. The tools do not deploy an always-running service.

```bash
# CPU/CUDA checks only:
build/modal-venv/bin/python tools/modal/run_bench.py --mode validate
# Compare configurations from a JSON file:
build/modal-venv/bin/python tools/modal/run_bench.py --gpu L40S --mode tune \
    --config-file tools/modal/cases/tune_batch.json
# Memory/race/synchronization checks:
build/modal-venv/bin/python tools/modal/run_bench.py --mode tune \
    --config-file tools/modal/cases/sanitize.json
```

Advanced controls are `MADDY_CUDA_MODE=fused|graph`, `MADDY_CUDA_CACHE=0..7`,
`MADDY_CUDA_THREADS`, `MADDY_CUDA_WIDE`, and `MADDY_CUDA_GRAPH_THREADS`. Normal runs need none
of them. CUDA device selection uses `MADDY_CUDA_DEVICE` (default 0).

## Shared-state optimization follow-up

The original cache=2 kernel cached positions and quaternions, but bonded forces still read
coordinates and Euler angles from global memory and integration wrote global coordinates every
step. Nsight Compute measured 75.60% of peak L2 throughput, despite a 99.96% L2 hit rate and
only 0.20% DRAM throughput. This was L2-to-SM traffic, not a lack of device-memory capacity.
The new default cache=6 keeps the complete coordinate state in shared memory across up to
1,000 steps. Its measured L2 throughput is 37.46%, compute throughput rises from 44.68% to
63.55%, and the profiled 1,000-step kernel falls from 12.471 ms to 9.002 ms. Profiling uses
replayed kernels and is separate from the end-to-end timing comparison.

The packed position/quaternion layout alone improved throughput by about 5%. Moving the
complete state on-chip supplied most of the gain. Caching complete rotation matrices or
quaternions on top of that gave no further gain on the paper workload; recomputing rotations
from the shared angles uses only six floats per particle and was slightly faster.
Advanced cache policies: 0 none; 1 positions; 2 positions/quaternions in padded records;
3 packed positions/quaternions; 4 full shared force reads with global integration;
5 full shared stepping with quaternions; 6 full shared stepping with Euler angles (default);
7 full shared stepping with rotation matrices. The experimental policies remain available for
reproducible A/B comparisons. See [the follow-up results](benchmarks/cuda_cache_results.md).
