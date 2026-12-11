# MADDY · Microtubule Assembly and Disassembly DYnamics

MADDY simulates a microtubule at single-monomer resolution. Follow a growing tip as it incorporates dimers, watch protofilaments peel away during shortening, or measure when a shrinking lattice returns to growth. The C++ simulator integrates three-dimensional Langevin dynamics with an Apple Metal backend and a CPU reference implementation.

![Animation of a microtubule simulation from the original MADDY repository](ring.gif)

[Research paper](https://doi.org/10.1016/j.csbj.2022.01.028) · [Run a simulation](#run-a-simulation) · [Examples](#choose-an-experiment) · [Metal benchmarks](#metal-performance) · [Citation](#citation)

## From the paper

**Abstract in brief.** What distinguishes a growing microtubule tip from one about to undergo catastrophe? The authors represented each αβ-tubulin dimer as two interacting beads and calibrated the model against measured growth and shortening rates and the force that peeling protofilaments exert on the Dam1 complex. They then used simulated trajectories and machine learning to distinguish growth, catastrophe, shortening and rescue. Microtubule length and longitudinal curvature were informative at both 25 and 250 μM tubulin. Other features depended on concentration, including tip width at 25 μM and the number of hydrolyzed dimers at 250 μM. [Read the published abstract](https://pubmed.ncbi.nlm.nih.gov/35242287/#abstract).

## Run a simulation

Check out the Metal branch.

```bash
git clone -b metal-opt https://github.com/klyshko/MT.git
cd MT
```

**Apple Silicon.** With the Xcode Command Line Tools installed, build the Metal backend and run the flared paper disassembly example.

```bash
./build_mac.sh
(cd examples/disassembly_paper && ../../build/maddy config.conf backend=metal runnum=8 steps=100000 stride=10000)
```

## Choose an experiment

| Example | Starting system and question |
|---|---|
| [Paper disassembly](examples/disassembly_paper/) | A 13-protofilament tube with 39 dimers per protofilament and four flared dimers at each tip. Follow peeling and shortening. |
| [Paper growth](examples/assembly_paper/) | A three-dimer-layer seed with a soluble tubulin reservoir at 30 μM. Follow incorporation at the growing end. |
| [Assembly](examples/assembly/) and [disassembly](examples/disassembly/) | Smaller examples for exploring parameters and comparing backends. |

Each example has a `config.conf` for run control and points to force-field and solution-condition files. Run the executable from the example directory so relative paths resolve. The paper shortening example documents two choices for these simulations: reduced bending stiffness for the 200 ps timestep and contact-graph membership for nucleotide exchange. [Model parameters and observables](docs/model-and-backends.md).

## Inspect a trajectory

From the repository root, run `python3 tools/viewer/serve.py`, then open **http://localhost:8000** and select the example or run folder. The viewer plays replicas together and plots microtubule length and GDP fraction. Positions are saved in `dcd/traj_<run>.dcd` and Euler angles in the matching `.dcd_ang` file. The starting PDB and position DCD can also be opened in VMD. [Viewer guide](tools/viewer/README.md).

For shortening runs, compare the length attached to the lattice with the length of the closed tube. A protofilament can remain connected to the seed after its tip has peeled outward. The lattice output records that distinction for each replica. [Contact-graph measurements](docs/model-and-backends.md#microtubule-length-from-the-contact-graph).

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

On a separate Apple M1, a CUDA-inspired packed-position experiment at 1,014 beads and eight replicas measured **31,820 → 33,883 steps/s** after warm-up (+6.5%). The uncached control also showed run-to-run variability. The patch and data are available for replication. [Comparison of Metal and CUDA optimizations](https://github.com/klyshko/MT/blob/main/docs/benchmarks/backend-transfer.md).

## Citation

If you use MADDY in your research, please cite the model paper:

Evgenii Kliuchnikov, Eugene Klyshko, Maria S. Kelly, Artem Zhmurov, Ruxandra I. Dima, Kenneth A. Marx, and Valeri Barsegov (2022). **Microtubule assembly and disassembly dynamics model: Exploring dynamic instability and identifying features of Microtubules’ Growth, Catastrophe, Shortening, and Rescue.** *Computational and Structural Biotechnology Journal*, **20**, 953–974. [doi:10.1016/j.csbj.2022.01.028](https://doi.org/10.1016/j.csbj.2022.01.028).

GitHub’s **Cite this repository** menu provides the preferred paper citation in APA and BibTeX. [Citation metadata](CITATION.cff).

## License and project history

The [main branch](https://github.com/klyshko/MT/tree/main) also includes the native NVIDIA CUDA backend, local Linux and Modal recipes, and matched RTX benchmarks. MADDY software is distributed under the [MIT License](LICENSE). The original CUDA implementation, including its MPI and hydrodynamic-interaction options, is preserved on [old-cuda](https://github.com/klyshko/MT/tree/old-cuda).
