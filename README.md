# MADDY · Microtubule Assembly and Disassembly DYnamics

MADDY simulates a microtubule at single-monomer resolution. Follow a growing tip as it incorporates dimers, watch protofilaments peel away during shortening, or measure when a shrinking lattice returns to growth. The C++ simulator integrates three-dimensional Langevin dynamics with native NVIDIA CUDA and Apple Metal backends and a CPU reference implementation.

![Animation of a microtubule simulation from the original MADDY repository](ring.gif)

[Research paper](https://doi.org/10.1016/j.csbj.2022.01.028) · [Run a simulation](#run-a-simulation) · [Examples](#choose-an-experiment) · [CUDA benchmarks](#cuda-performance) · [Metal benchmarks](#metal-performance) · [Citation](#citation)

## From the paper

**Abstract in brief.** What distinguishes a growing microtubule tip from one about to undergo catastrophe? The authors represented each αβ-tubulin dimer as two interacting beads and calibrated the model against measured growth and shortening rates and the force that peeling protofilaments exert on the Dam1 complex. They then used simulated trajectories and machine learning to distinguish growth, catastrophe, shortening and rescue. Microtubule length and longitudinal curvature were informative at both 25 and 250 μM tubulin. Other features depended on concentration, including tip width at 25 μM and the number of hydrolyzed dimers at 250 μM. [Read the published abstract](https://pubmed.ncbi.nlm.nih.gov/35242287/#abstract).

## Run a simulation

Clone the repository and run the commands for your hardware from its root.

```bash
git clone -b main https://github.com/klyshko/MT.git
cd MT
```

**NVIDIA GPU on Linux.** This example uses the tested RTX PRO 6000 Blackwell build with CUDA 12.8 and CMake 3.24 or later. For L40S, set the architecture to `89`. The short run saves a frame every 10,000 steps. To use the production preset, omit the command-line overrides. [CUDA build and hardware guide](docs/cuda-performance.md).

```bash
cmake -S . -B build-cuda -DCMAKE_BUILD_TYPE=Release \
  -DMADDY_WITH_CUDA=ON -DMADDY_WITH_METAL=OFF -DCMAKE_CUDA_ARCHITECTURES=90-virtual
cmake --build build-cuda -j
(cd examples/disassembly_cuda && ../../build-cuda/maddy config.conf runnum=8 steps=100000 stride=10000)
```

**Apple Silicon.** With the Xcode Command Line Tools installed, build the Metal backend and run the same starting structure and force field.

```bash
./build_mac.sh
(cd examples/disassembly_paper && ../../build/maddy config.conf backend=metal runnum=8 steps=100000 stride=10000)
```

**Modal.** For a bounded GPU benchmark, use Python 3.12 in an environment with Modal authentication configured. The runner keeps logs and results under `build/`. [Modal workflow and budget controls](docs/cuda-performance.md#modal-workflow-and-budget).

```bash
python3.12 -m venv build/modal-venv
build/modal-venv/bin/pip install -r tools/modal/requirements.txt
build/modal-venv/bin/python tools/modal/run_bench.py --mode tune \
  --config-file tools/modal/cases/paper_kernel_bench.json
```

## Choose an experiment

| Example | Starting system and question |
|---|---|
| [Paper disassembly](examples/disassembly_paper/) | A 13-protofilament tube with 39 dimers per protofilament and four flared dimers at each tip. Follow peeling and shortening. |
| [Paper growth](examples/assembly_paper/) | A three-dimer-layer seed with a soluble tubulin reservoir at 30 μM. Follow incorporation at the growing end. |
| [CUDA disassembly preset](examples/disassembly_cuda/) | The paper disassembly structure and force field, configured for 188 parallel replicas on an RTX PRO 6000. |
| [Assembly](examples/assembly/) and [disassembly](examples/disassembly/) | Smaller examples for exploring parameters and comparing backends. |

Each example has a `config.conf` for run control and points to force-field and solution-condition files. Run the executable from the example directory so relative paths resolve. The paper shortening example documents two choices for these simulations: reduced bending stiffness for the 200 ps timestep and contact-graph membership for nucleotide exchange. [Model parameters and observables](docs/model-and-backends.md).

## Inspect a trajectory

From the repository root, run `python3 tools/viewer/serve.py`, then open **http://localhost:8000** and select the example or run folder. The viewer plays replicas together and plots microtubule length and GDP fraction. Positions are saved in `dcd/traj_<run>.dcd` and Euler angles in the matching `.dcd_ang` file. The starting PDB and position DCD can also be opened in VMD. [Viewer guide](tools/viewer/README.md).

For shortening runs, compare the length attached to the lattice with the length of the closed tube. A protofilament can remain connected to the seed after its tip has peeled outward. The lattice output records that distinction for each replica. [Contact-graph measurements](docs/model-and-backends.md#microtubule-length-from-the-contact-graph).

## CUDA performance

![CUDA speedup on one RTX PRO 6000, showing the historical comparison and two production-kernel improvements](docs/benchmarks/cuda-speedup.svg)

The 1,014-bead shortening preset reached **127,760 steps/s per replica** with 188 replicas on one RTX PRO 6000, or **24.02 million replica-steps/s** in total. This is the median simulation-loop rate across three two-million-step runs with output every 250,000 steps. The timer includes the first simulation interval. [Protocol, raw runs and L40S results](docs/benchmarks/cuda_paper_kernel.md).

The historical comparison below used a different workload: 64 replicas on the same RTX, 10,000 steps, geometric tube membership and output every 2,000 steps. Each speedup uses the original CUDA commit as its baseline.

| Commit | Implementation | Steps/s per replica | Speedup |
|---|---|---:|---:|
| `e5cbb9c` | Original CUDA | 166.5 | 1.00× |
| `a80b7a7` | Batched native CUDA backend | 57,356.9 | 344.48× |
| `925812b` | Coordinates and angles retained in shared memory between steps | 68,823.7 | 413.34× |

[Historical benchmark method](docs/benchmarks/master_comparison.md) · [CUDA validation](docs/benchmarks/cuda_cache_results.md) · [Metal performance and validation](docs/model-and-backends.md#apple-metal-performance)

Two longer paired experiments isolate the later implementation changes on the RTX PRO 6000. Each pair uses the flared 1,014-bead tube, 188 replicas, contact-graph membership, two million steps and output every 250,000 steps. Each row compares medians within one GPU allocation.

| Commit | Change | Previous steps/s | New steps/s | Gain over preceding kernel |
|---|---|---:|---:|---:|
| `925812b` | Keep coordinates and angles on chip across the batch | 82,895 | 114,080 | +37.6% |
| `5e2b195` | Specialize the paper kernel, vote on displacement and prune neighbor scans | 114,094 | 127,760 | +12.0% |

[Shared-memory experiment](docs/benchmarks/cuda_cache_results.md) · [Neighbor-search experiment](docs/benchmarks/cuda_paper_kernel.md)

## Metal performance

![Speedup of the batched Metal kernel on an Apple M4, from 12.2× to 17.0× depending on bead count](docs/benchmarks/metal-speedup.svg)

The original Metal port introduced in `3f28ceb` dispatched work step by step. Commit `0f462fb` moved batches of up to 1,000 steps onto the GPU, cached neighboring particles in threadgroup memory and introduced displacement-triggered neighbor lists. Each row compares the same structure and ten replicas on the same Apple M4. The original report gives rounded rates, with a 60-second timing for 520 beads and 30,000-step runs for the other sizes.

| Beads per replica | Initial Metal port, steps/s | Batched Metal, steps/s | Speedup |
|---:|---:|---:|---:|
| 520 | 14,700 | 180,000 | ≈12.2× |
| 910 | 6,600 | 101,000 | ≈15.3× |
| 1,040 | 5,600 | 81,000 | ≈14.5× |
| 1,300 | 3,700 | 63,000 | ≈17.0× |
| 1,560 | 2,700 | 45,000 | ≈16.7× |

[Original M4 timing report](https://github.com/klyshko/MT/blob/0f462fb/README.md) · [M4 kernel profile](docs/model-and-backends.md#apple-metal-performance)

On a separate Apple M1, a CUDA-inspired packed-position experiment at 1,014 beads and eight replicas measured **31,820 → 33,883 steps/s** after warm-up (+6.5%). The uncached control also showed run-to-run variability. The patch and data are available for replication. [Comparison of Metal and CUDA optimizations](docs/benchmarks/backend-transfer.md).

## Citation

If you use MADDY in your research, please cite the model paper:

Evgenii Kliuchnikov, Eugene Klyshko, Maria S. Kelly, Artem Zhmurov, Ruxandra I. Dima, Kenneth A. Marx, and Valeri Barsegov (2022). **Microtubule assembly and disassembly dynamics model: Exploring dynamic instability and identifying features of Microtubules’ Growth, Catastrophe, Shortening, and Rescue.** *Computational and Structural Biotechnology Journal*, **20**, 953–974. [doi:10.1016/j.csbj.2022.01.028](https://doi.org/10.1016/j.csbj.2022.01.028).

GitHub’s **Cite this repository** menu provides the preferred paper citation in APA and BibTeX. [Citation metadata](CITATION.cff).

## License and project history

MADDY software is distributed under the [MIT License](LICENSE). The original CUDA implementation, including its MPI and hydrodynamic-interaction options, is preserved on [old-cuda](https://github.com/klyshko/MT/tree/old-cuda).
