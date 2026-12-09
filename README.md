# MADDY - Microtubule Assembly and Disassembly DYnamics

Langevin dynamics of coarse-grained tubulin (one bead per monomer, 6 degrees of freedom each),
reproducing microtubule growth, catastrophe, shortening and rescue.
Paper: Kliuchnikov, Klyshko et al., *CSBJ* 2022, [doi:10.1016/j.csbj.2022.01.028](https://doi.org/10.1016/j.csbj.2022.01.028).

![](ring.gif)

This branch (`metal-port`) runs on **Apple silicon GPUs via Metal**, with a CPU reference
backend for any platform. The original CUDA version is on `master`.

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
`backend` (`metal` | `cpu`), `LJ_regularization` (was the `REGULARIZATION` compile option),
`max_walltime` (seconds; stop cleanly at the next stride) and `state_file` (e.g.
`dcd/state_<run>.txt`: one line per frame with a 0 = GDP / 1 = GTP / 2 = reservoir code per
particle).

## Code layout

```
src/
  physics/maddy_physics.h      force field, pair search, integrator, RNG -- shared by CPU and Metal
  backend/backend.h            backend interface (buffers live in host/GPU shared memory)
  backend/cpu/                 reference backend (loops over the shared kernel bodies)
  backend/metal/               Metal kernels (.metal) and host code (.mm)
  core/                        parameters (config parsing) and topology construction
  sim/                         time loop; host-side analysis between output frames
                               (tube length, free-tubulin reservoir)
  io/                          PDB / DCD / XYZ readers and writers, trajectory output
  util/                        config reader, error handling, timer, ran2
examples/                      ready-to-run disassembly and assembly setups
initial/, scripts/structs/     starting structures; scripts/ has generators and analysis
tests/compare_backends.sh      CPU vs Metal trajectory comparison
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
