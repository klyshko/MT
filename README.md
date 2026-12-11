# MADDY · Microtubule Assembly and Disassembly DYnamics

GPU-accelerated Langevin simulations of microtubule growth, catastrophe, shortening, and rescue. Runs on Apple Metal, with a CPU reference backend.

[Apple Silicon setup](#run-a-simulation) · [NVIDIA and Modal setup](https://github.com/klyshko/MT/blob/main/docs/cuda-performance.md) · [Growth example](examples/assembly_paper/) · [Shortening example](examples/disassembly_paper/) · [Trajectory viewer](tools/viewer/README.md)

<div align="center">
  <img src="ring.gif" alt="Original MADDY microtubule animation" width="420">
  <h2>The paper</h2>
  <p><a href="https://doi.org/10.1016/j.csbj.2022.01.028"><strong>Microtubule assembly and disassembly dynamics model: Exploring dynamic instability and identifying features of Microtubules’ Growth, Catastrophe, Shortening, and Rescue</strong></a></p>
  <p>Evgenii Kliuchnikov, Eugene Klyshko, Maria S. Kelly, Artem Zhmurov, Ruxandra I. Dima, Kenneth A. Marx, and Valeri Barsegov.<br><em>Computational and Structural Biotechnology Journal</em> 20 (2022), 953–974.</p>
  <p>MADDY represents each tubulin monomer as one bead. The paper calibrates the model against measured growth and shortening rates and the force exerted by peeling protofilaments on Dam1. The authors then use simulated trajectories and machine learning to identify features that distinguish the four kinetic states.</p>
  <p><a href="https://pubmed.ncbi.nlm.nih.gov/35242287/#abstract">Full abstract</a> · <a href="CITATION.cff">Citation metadata</a></p>
  <h3>Supplementary movies</h3>
  <p><a href="https://pmc-oa-opendata.s3.amazonaws.com/PMC8861655.1/mmc2.zip"><strong>Disassembly · Movie S1</strong></a> · <a href="https://pmc-oa-opendata.s3.amazonaws.com/PMC8861655.1/mmc3.zip"><strong>Assembly · Movie S2</strong></a> · <a href="https://pmc-oa-opendata.s3.amazonaws.com/PMC8861655.1/mmc4.zip"><strong>Assembly · Movie S3</strong></a></p>
  <p><sub>Original AVI movies in ZIP archives from <a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC8861655/#s0115">PubMed Central</a>.</sub></p>
</div>

## Run a simulation

From the repository root on Apple Silicon with the Xcode Command Line Tools installed:

```bash
./build_mac.sh
(cd examples/disassembly_paper && ../../build/maddy config.conf runnum=8 steps=100000 stride=10000)
```

## GPU speedup

![Metal batching speedup by bead count on an Apple M4](docs/benchmarks/metal-speedup.svg)

Each Metal point compares ten replicas of the same system on one Apple M4. [Metal timings and profile](docs/model-and-backends.md#apple-metal-performance) · [Cross-backend experiments](https://github.com/klyshko/MT/blob/main/docs/benchmarks/backend-transfer.md)

[MIT License](LICENSE) · [Original CUDA branch](https://github.com/klyshko/MT/tree/old-cuda)

## Optimization history

| Commit | Optimization | Measured speedup |
|---|---|---:|
| [`0f462fb`](https://github.com/klyshko/MT/commit/0f462fb) | Batched Metal stepping, threadgroup caching, and Verlet lists | 12.2–17.0× vs. initial Metal port on M4 |
