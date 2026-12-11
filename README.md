# MADDY - Microtubule Assembly and Disassembly DYnamics

Langevin dynamics of coarse-grained tubulin (one bead per monomer, 6 degrees of freedom each),
reproducing microtubule growth, catastrophe, shortening and rescue.
Paper: Kliuchnikov, Klyshko et al., *CSBJ* 2022, [doi:10.1016/j.csbj.2022.01.028](https://doi.org/10.1016/j.csbj.2022.01.028).

![](ring.gif)

This branch (`cuda-opt`) adds an optimized **native NVIDIA CUDA backend** to the Apple Metal
port, with CPU and Metal reference backends retained. The original CUDA version is on `master`.

For the 1,014-bead paper disassembly workload, the performance preset is **188 replicas on
RTX PRO 6000 Blackwell**. Use **142 replicas on L40S** for slightly lower cost per replica-step.
See [CUDA build instructions, measured results, and Modal workflow](docs/cuda-performance.md).
The CUDA preset is `examples/disassembly_cuda/`.

On the paper workload, `5e2b195` reached **127,760 steps/s per replica with 188 replicas**
(24.02 million replica-steps/s), **12.0% above the previous CUDA kernel** in a matched test.
[Measurements and reproduction instructions](docs/benchmarks/cuda_paper_kernel.md).

## CUDA improvements relative to master

Measured December 10, 2026 on one RTX PRO 6000 Blackwell allocation: **64 replicas ×
1,014 beads**, 10,000 steps per run, 200 ps timestep, output every 2,000 steps.
Three repetitions per commit; the table reports median simulation wall throughput.
Every speedup uses the pinned `master` commit as its baseline.

| Commit | Cumulative changes | Steps/s per replica | Speedup vs master | Improvement vs master |
|---|---|---:|---:|---:|
| `e5cbb9c` | Original CUDA on `master` (baseline) | 166.5 | 1.00× | +0.0% |
| `a80b7a7` | Native CUDA backend, batched asynchronous stepping, resident buffers, optimized force/RNG work; includes the preceding Metal-port refactor | 57,356.9 | 344.48× | +34,347.5% |
| `925812b` | Keep complete coordinate/angle state in shared memory across force, neighbor search and integration steps | 68,823.7 | 413.34× | +41,234.3% |

Master synchronizes the GPU after each checked kernel launch; the optimized backend batches
up to 1,000 steps per launch. The cumulative gains above include removal of those repeated
host/device round trips and depend on this GPU/CPU setup. Master has a fixed 100-entry
per-replica array, so all revisions use a safe common batch of 64.

This short comparison uses `on_tube=geometry`, which master supports, with energy/state/lattice
output off. Its frequent output makes these rates different from the normal paper preset:
**188 replicas and stride 250,000 reached 114,080 steps/s, or 21.45 million replica-steps/s**.
The shared-state change alone improved that longer paired benchmark by **37.6%**.

[Protocol and reproduction](docs/benchmarks/master_comparison.md) ·
[Raw commit-comparison results](docs/benchmarks/raw/master_comparison.json) ·
[Production-stride results](docs/benchmarks/cuda_cache_results.md).

Tests rerun: **17 CPU/CUDA cases, five DCD comparison guards, and the 300-step CPU/Metal
regression passed**. All nine historical-commit benchmark runs produced finite saved trajectories.

## Build

macOS (Xcode Command Line Tools are enough):

```bash
./build_mac.sh                      # -> build/maddy
# or, with CMake:
cmake -B build && cmake --build build -j
```

Linux / CPU only: `cmake -B build && cmake --build build -j` (Metal is switched off automatically).

## Run

```bash
cd examples/disassembly            # or examples/assembly
../../build/maddy config.conf      # any key can be overridden: steps=1000 backend=cpu runnum=1
```

Outputs (relative to the run folder): `dcd/traj_<run>.dcd` (positions) and `.dcd_ang` (Euler
angles), `dcd/hydrolysis.pdb` (GTP state in the occupancy column), `mt_len.dat` (tube length in
nm per trajectory), `result_xyz.pdb` / `result_ang.pdb` (final frame). Visualize with VMD.

Config files: `config.conf` (run control, files), `forcefield.conf` (potentials),
`conditions.conf` (temperature, viscosity, concentration, hydrolysis). New keys in this branch:
`backend` (`cuda` | `metal` | `cpu`), `LJ_regularization` (was the `REGULARIZATION` compile option),
`max_walltime` (seconds; stop cleanly at the next stride) and `state_file` (e.g.
`dcd/state_<run>.txt`: one line per frame with a 0 = GDP / 1 = GTP / 2 = reservoir code per
particle), and the lattice-graph keys below.

## Growth: free tubulin options

Two keys of `config.conf` for growth runs with `is_const_conc yes` (defaults keep the original behaviour):

- `free_association no` — two monomers that are both off the tube do not bond (no Morse attraction or bending between them), so free tubulin stays as single dimers and only adds to the microtubule. Best with `on_tube graph`, which also makes the chemostat count free tubulin from the contact graph.
- `insert_region box` — the chemostat puts each new dimer at a random place inside the box, at least 8 nm from every particle. The default, `top`, inserts just above the box top; at the paper viscosity a dimer diffuses only ~15 nm in 200 us, so dimers inserted there need ~100 ms to reach a seed at the bottom of a 400 nm box.

`examples/assembly_paper` is the paper growth set (D_long 16.5, D_lat 8.5, theta0 0.1, no hydrolysis, 30 uM) with both options, growing from a 3-dimer-layer seed (`initial/*_seed3_res300.pdb`: 78 seed monomers + 300 reservoir dimers).

## Paper parameter set (MT shortening)

`examples/disassembly_paper/` runs disassembly with the shortening force field of the CSBJ 2022
paper (Table 1: D_long 12.0, D_lat 6.7 kcal/mol, a_lat 4.0 nm^-1, B_theta 1.7e3 pN nm/rad^2 =
244.7 kcal/mol/rad^2, K 2.1e3 pN/nm = 302.2 kcal/mol/nm^2, theta0 0.1/0.2 rad for GTP/GDP,
LJ eps 0.5 kcal/mol and sigma 3.5 nm) on a 39-dimer tube whose top 4 dimers start flared
(`initial/xyz_78_flare4.pdb`, made with `scripts/make_flared.py`). Two deviations from the paper:
B_psi = B_phi = 40000 kcal/mol/rad^2 instead of 80600, because 80600 is unstable at dt = 200 ps
(see the comment in its forcefield.conf), and `on_tube graph`, so curled protofilaments keep GDP.

## Microtubule length from the contact graph

At every output frame the simulation builds the contact graph of each trajectory: every monomer
has four binding sites (bottom, top, two lateral), and a site is bound to the partner whose Morse
bond energy is below `-contact_energy_fraction * D` (default 0.5: longitudinal site distance
< 0.41 nm, lateral < 0.25 nm, about 9 and 6 thermal standard deviations of an intact bond). The
intra-dimer spring always counts as bound. Candidates come from the bond lists the simulation
already keeps, so this costs O(N) per frame. From the graph (`src/sim/lattice_graph.cpp`):

| quantity          | definition                                                                  |
|-------------------|-----------------------------------------------------------------------------|
| PF length         | monomers reached from each protofilament's lowest alpha along top-site bonds |
| attached length   | up to the PF's highest monomer that still has a lateral bond to another PF   |
| wall length       | consecutive monomers from the seed with all lateral sites bound (sites that are empty in a perfect lattice, i.e. the seam's 3-monomer stagger at the ends, are not required) |
| closed tube       | smallest wall length = complete lateral rings (one broken bond ends it)     |
| lattice/fragments | connected components: the one(s) holding the seeds vs. detached oligomers   |

PF length minus attached length is the curled or peeled part at the tip. The closed-tube length
is strict and reacts to single transient lateral breaks; attached length is the robust tube
length. Unlike the old geometric criterion (`mt_len.dat`: monomers within a radius and tilt
window, kept because hydrolysis and the barrier terms use it), these lengths follow actual bonds.

Config keys (config.conf): `lattice_file` (default `lattice_<run>.dat`; `none` to switch off):
one line per frame with the summary columns and the per-PF lengths in monomers (1 monomer = 4 nm);
`graph_file` (default off, e.g. `dcd/graph_<run>.bin`): the full graph per frame (int32 partner
per site, about 8 KB per frame for 520 monomers); `contact_energy_fraction` (default 0.5).
`tools/lattice/read_graph.py` reads both files (`read_graph`, `read_lattice`, edge lists).

`on_tube` (default `geometry`) decides which dimers count as part of the tube for hydrolysis
(GTP -> GDP only on the tube) and nucleotide exchange (GDP -> GTP after two output frames off the
tube). `geometry` is the original radius/tilt window, which also exchanges GDP in curled
protofilaments that are still bonded (tilt > 1 rad). `graph` uses the contact graph: a dimer is
on the tube while it is connected to a protofilament seed, so curled protofilaments stay GDP and
only detached dimers and oligomers exchange. `mt_len.dat` keeps the geometric count either way.

## Code layout

```
src/
  physics/maddy_physics.h      force field, pair search, integrator, RNG -- shared by CPU, CUDA and Metal
  backend/backend.h            backend interface, device buffers and host views
  backend/cpu/                 reference backend (loops over the shared kernel bodies)
  backend/cuda/                native CUDA backend with resident device state
  backend/metal/               Metal kernels (.metal) and host code (.mm)
  core/                        parameters (config parsing) and topology construction
  sim/                         time loop; host-side analysis between output frames
                               (tube length, free-tubulin reservoir, lattice contact graph)
  io/                          PDB / DCD / XYZ readers and writers, trajectory output
  util/                        config reader, error handling, timer, ran2
examples/                      ready-to-run disassembly and assembly setups
initial/, scripts/structs/     starting structures; scripts/ has generators and analysis
tests/compare_backends.sh      CPU vs Metal trajectory comparison
tools/viewer/, tools/lattice/  web trajectory viewer; lattice-graph file readers
```

The Metal shaders are compiled at start-up from source embedded in the binary
(`cmake/embed_metal.sh`), so the separate Xcode Metal toolchain is not needed.

## Performance

Time stepping runs entirely on the GPU between output frames: one kernel (`maddy_run`) advances
up to 1000 steps per dispatch with one threadgroup per trajectory, doing neighbour lists, bond
search, hydrolysis Monte Carlo, forces and integration with only threadgroup barriers in between.
Each thread keeps its particle's force and random-number state in registers for the whole batch;
neighbours' positions and orientations (as quaternions) are cached in threadgroup memory. The
host picks the first kernel variant that fits the trajectory size (printed at start-up):

| variant           | threadgroup cache            | particles per thread | fits (Apple M4)  |
|-------------------|------------------------------|----------------------|------------------|
| `maddy_run_c2_o1` | positions + quaternions      | 1                    | up to 1024       |
| `maddy_run_c2_o2` | positions + quaternions      | 2                    | up to 1024 *     |
| `maddy_run_c1_o2` | positions                    | 2                    | up to 2048       |
| `maddy_run_c0_o0` | none (state in device memory)| any                  | any              |

\* only used if the GPU allows fewer than 1024 threads per threadgroup. `MADDY_RUN_VARIANT=<name>`
forces a variant (testing). Thread count matters more than caching: halving the threads per
trajectory costs ~40%, dropping the cache ~8%.

The excluded-volume list is a Verlet list of 7.6 nm (bond search radius 6.6 nm + 1 nm skin),
rebuilt whenever a particle has moved more than half the skin since the last build, instead of a
15 nm list rebuilt every `LJPairsUpdateFreq` steps. It holds every pair the forces and the bond
search need at all times, so the dynamics are unchanged; bond lists are still rebuilt every
`LJPairsUpdateFreq` steps. (`LJPairsCutoff` now caps the list radius; below 7.6 nm the original
schedule-only rebuild is used.)

10 disassembly replicas on an Apple M4, steps/s (first row: 60 s timed run; others: 30,000-step runs):

| monomers per replica | before (metal-port) | now     | speed-up |
|----------------------|---------------------|---------|----------|
| 520 (`xyz_40`)       | 14,700              | 180,000 | 12x      |
| 910 (`xyz_70`)       | 6,600               | 101,000 | 15x      |
| 1040 (`xyz_60_20`)   | 5,600               | 81,000  | 15x      |
| 1300 (`xyz_100`)     | 3,700               | 63,000  | 17x      |
| 1560 (`xyz_120`)     | 2,700               | 45,000  | 17x      |

Throughput scales with GPU cores: each trajectory runs on one core, so on the 10-core M4 1 to 10
replicas take the same time per step, and 11 to 20 take twice as long. Use a multiple of the core
count.

### Where the time goes (profile, 10 x 520 monomers, M4)

The Metal backend prints `GPU busy ... us per step` at the end of a run (GPU execution time from
command-buffer timestamps). At 5.45 us per step the GPU is busy 96-99% of the wall time, so the
host adds almost nothing. Compiling parts of the kernel out gives this approximate split:

| part                                              | us per step | share |
|---------------------------------------------------|-------------|-------|
| forces, excluded-volume (LJ) loop                 | 1.2         | 22%   |
| forces, bonded terms (spring, Morse, bending)     | 0.7         | 13%   |
| forces, rest (own frame sin/cos, list loads)      | 0.9         | 16%   |
| random numbers in the integrator                  | 0.84        | 15%   |
| two threadgroup barriers                          | 0.8         | 15%   |
| rest of integration and cache refresh             | ~0.65       | 12%   |
| loop, list rebuilds, hydrolysis, dispatch         | 0.37        | 7%    |

Each core is at its throughput limit with one 520-particle trajectory: running two smaller
threadgroups per core does not raise replica-steps per second. Further speed-ups therefore have
to remove work (cheaper random numbers, fewer LJ candidates, fewer barriers), not add parallelism.

## Validation

The CPU backend was checked against the original CUDA kernels (run on CPU through a CUDA shim)
from identical inputs and random seeds: trajectories agree to float round-off (max deviation
~1e-5 nm in positions, ~1e-6 rad in angles over 300 steps of disassembly; same for assembly with
reservoir insertion, walls and two trajectories). `tests/compare_backends.sh` checks Metal against
the CPU backend.

The batched GPU version was checked against the version before it on the CPU backend: without
hydrolysis, disassembly trajectories are bit-identical over 2000 steps; assembly trajectories are
bit-identical when lists are rebuilt every step (otherwise they differ only through the earlier
LJ list update after reservoir insertion, see below). With hydrolysis, GDP accumulation over 10
replicas matches within statistical noise.

## Differences from the CUDA version

* Not ported yet: hydrodynamic interactions (`tea_on`), MPI.
* Fixed: in static-bond mode (`is_assembly no`) the longitudinal bond list was sized for one
  neighbour but filled with two, overwriting neighbouring entries.
* Neighbour lists no longer write past their capacity when full.
* Hydrolysis runs on the GPU with one Hybrid Taus stream per dimer instead of the host `rand()`,
  so trajectories with hydrolysis are statistically, not bitwise, equivalent to the original.
  Individual events are no longer printed; the log shows GDP dimer counts per frame.
* Dimers inserted from the reservoir (`is_const_conc yes`) get excluded-volume forces from the
  next step on; the original ignored them until the next scheduled list rebuild (up to
  `LJPairsUpdateFreq` steps).
* Other quirks of the original are kept on purpose and marked `ORIGINAL BEHAVIOUR` in the code.
