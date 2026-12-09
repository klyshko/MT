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
  sim/                         time loop; host-side analysis and Monte Carlo
                               (tube length, hydrolysis, free-tubulin reservoir)
  io/                          PDB / DCD / XYZ readers and writers, trajectory output
  util/                        config reader, error handling, timer, ran2
examples/                      ready-to-run disassembly and assembly setups
initial/, scripts/structs/     starting structures; scripts/ has generators and analysis
tests/compare_backends.sh      CPU vs Metal trajectory comparison
```

The Metal shaders are compiled at start-up from source embedded in the binary
(`cmake/embed_metal.sh`), so the separate Xcode Metal toolchain is not needed.

## Validation

The CPU backend was checked against the original CUDA kernels (run on CPU through a CUDA shim)
from identical inputs and random seeds: trajectories agree to float round-off (max deviation
~1e-5 nm in positions, ~1e-6 rad in angles over 300 steps of disassembly; same for assembly with
reservoir insertion, walls and two trajectories). `tests/compare_backends.sh` checks Metal against
the CPU backend.

## Differences from the CUDA version

* Not ported yet: hydrodynamic interactions (`tea_on`), MPI.
* Fixed: in static-bond mode (`is_assembly no`) the longitudinal bond list was sized for one
  neighbour but filled with two, overwriting neighbouring entries.
* Neighbour lists no longer write past their capacity when full.
* Other quirks of the original are kept on purpose and marked `ORIGINAL BEHAVIOUR` in the code.
