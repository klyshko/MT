# CUDA kernel for 1,014-bead disassembly

Commit `5e2b195` specializes the existing CUDA kernel for the paper trajectory dimensions and force switches. It uses a block-wide vote for particle displacement. When rebuilding the Lennard-Jones list, the kernel measures the minimum and maximum z coordinate of each consecutive group of eight beads. If that interval lies entirely outside the cutoff sphere, every bead in the group can be skipped. The bounds are recomputed at each rebuild and candidates retain their original order as protofilaments peel.

Each pair ran on one Modal GPU with the same flared input, 200 ps timestep, graph-based tube membership and output every 250,000 steps. The baseline selects the previous generic CUDA path with `MADDY_CUDA_PAPER=0`. The new path is selected automatically for compatible settings. Rates are medians of the simulation wall timer, including scheduled output and excluding process startup. The 188-replica comparison used three runs per path of two million steps each. The other comparisons used two runs per path of one million steps each.

| GPU and batch | Previous steps/s per replica | New steps/s per replica | Gain | Million replica-steps/s | Measurements |
|---|---:|---:|---:|---:|---|
| RTX PRO 6000 × 188 | 114,094 | 127,760 | 12.0% | 24.02 | [Raw runs](raw/20261210_205532_244258_RTX-PRO-6000_tune.json) |
| RTX PRO 6000 × 8 | 113,222 | 128,797 | 13.8% | 1.03 | [Raw runs](raw/20261210_205426_413552_RTX-PRO-6000_tune.json) |
| L40S × 142 | 110,974 | 119,984 | 8.1% | 17.04 | [Raw runs](raw/20261210_205440_895899_L40S_tune.json) |

Both GPUs passed six CUDA-to-CUDA trajectory comparisons. The checks cover partial batches, energy output, hydrolysis disabled, a shorter neighbor cutoff and fallback for walls and nonzero barriers. They check saved positions and angles within 0.002 nm and 0.0002 rad, respectively, and compare nucleotide states exactly. RTX also passed Compute Sanitizer memcheck, racecheck and synccheck. [RTX comparisons](raw/20261210_205357_196514_RTX-PRO-6000_validate.json) · [L40S comparisons](raw/20261210_205445_487695_L40S_validate.json) · [Sanitizer results](raw/20261210_205353_769735_RTX-PRO-6000_tune.json).

To reproduce the 188-replica comparison, run `tools/modal/run_bench.py --mode tune --config-file tools/modal/cases/paper_kernel_bench.json` with the Modal environment's Python. Use `--mode validate --config-file tools/modal/cases/paper_kernel_validation.json` for the CUDA reference comparisons.
