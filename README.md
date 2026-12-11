# MADDY · Microtubule Assembly and Disassembly DYnamics

GPU-accelerated Langevin simulations of microtubule growth, catastrophe, shortening, and rescue. Runs on NVIDIA CUDA and Apple Metal, with a CPU reference backend.

[NVIDIA and Modal setup](docs/cuda-performance.md) · [Apple Silicon setup](https://github.com/klyshko/MT/tree/metal-opt#run-a-simulation) · [Growth example](examples/assembly_paper/) · [Shortening example](examples/disassembly_paper/) · [Trajectory viewer](tools/viewer/README.md)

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

## GPU speedups

![CUDA speedups on the RTX PRO 6000 in matched 64-replica and 188-replica benchmarks](docs/benchmarks/cuda-speedup.svg)

The CUDA runs used 1,014 beads per replica. The 64-replica series compares commits against the original CUDA implementation. The two 188-replica pairs measure individual changes under the production settings, reaching **127,760 steps/s per replica**. [Historical protocol](docs/benchmarks/master_comparison.md) · [Shared-state measurements](docs/benchmarks/cuda_cache_results.md) · [Paper kernel measurements](docs/benchmarks/cuda_paper_kernel.md)

![Metal batching speedup by bead count on an Apple M4](docs/benchmarks/metal-speedup.svg)

Each Metal point compares ten replicas of the same system on one Apple M4. [Metal timings and profile](docs/model-and-backends.md#apple-metal-performance) · [Cross-backend experiments](docs/benchmarks/backend-transfer.md)

[MIT License](LICENSE) · [Original CUDA branch](https://github.com/klyshko/MT/tree/old-cuda)

## Optimization history

| Commit | Optimization | Measured speedup |
|---|---|---:|
| [`0f462fb`](https://github.com/klyshko/MT/commit/0f462fb) | Batched Metal stepping, threadgroup caching, and Verlet lists | 12.2–17.0× vs. initial Metal port on M4 |
| [`a80b7a7`](https://github.com/klyshko/MT/commit/a80b7a7) | Native CUDA with batched GPU stepping | 344.48× vs. original CUDA at 64 replicas |
| [`925812b`](https://github.com/klyshko/MT/commit/925812b) | Keep coordinates and angles in shared memory across steps | 413.34× vs. original CUDA at 64 replicas · +37.6% vs. prior kernel at 188 |
| [`5e2b195`](https://github.com/klyshko/MT/commit/5e2b195) | Specialize the paper kernel, vote on displacement, and prune neighbor scans | +12.0% vs. prior kernel at 188 replicas |
