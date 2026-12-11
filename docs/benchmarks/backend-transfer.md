# What transfers between Metal and CUDA?

## Metal to CUDA

Both backends assign a trajectory to a GPU workgroup, advance up to 1,000 steps per launch, keep random-number state in registers and rebuild a Verlet list when particles move far enough. Metal introduced this organization in `0f462fb`. CUDA adopted it in `a80b7a7`. The historical RTX comparison measures the cumulative port, including changes to synchronization and memory access. It cannot assign the 344× gain to batching alone. [Matched historical comparison](master_comparison.md).

Metal also caches orientation quaternions to avoid recomputing rotations. CUDA already tested that choice in its full shared-memory implementation. At 188 replicas on the RTX PRO 6000 the quaternion, Euler-angle and rotation-matrix variants measured 112,060, 113,130 and 112,346 steps/s, respectively, in one-million-step sweeps. All three were close. The default Euler layout occupies less shared memory. [Cache-layout measurements](cuda_cache_results.md).

## CUDA to Metal

CUDA experiments found that packing per-particle state could reduce memory traffic. We tested a smaller change to Metal: store each cached position as three floats instead of four, keep quaternions aligned and reduce the host's threadgroup-memory request accordingly. This lowers the position-plus-quaternion footprint from 32 to 28 bytes per bead. It leaves the forces, integration and random-number algorithm intact.

| Beads | Kernel selected on this Apple M1 | Original steps/s | Packed steps/s | Ratio |
|---:|---|---:|---:|---:|
| 1,014 | Position + quaternion cache, two particles per thread | 31,820 | 33,883 | 1.065× |
| 1,040 | Uncached fallback in both builds | 30,642 | 29,325 | 0.957× |

Each row uses eight replicas, the same laptop, inputs, seed and output settings. The 1,014-bead case uses the flared paper example. The 1,040-bead case substitutes the paired `scripts/structs/*_60_20.pdb` inputs. Each build ran three times in the order original, packed, packed, original, original, packed. Rates are medians in steps/s per replica from steps 25,000 through 125,000. We reconstructed elapsed time from the simulator's cumulative progress rates. The interval includes scheduled output and excludes the first 25,000 steps. [Individual timings](raw/metal_m1_packing.json).

The result at 1,014 beads warrants a longer run. One packed run overlapped the original range, and the unchanged fallback illustrates the variability on this laptop. The production code retains its current layout. To try the exact experiment in a clean checkout, run `git apply docs/benchmarks/metal-packed-positions.patch` and rebuild with `./build_mac.sh`. [Experiment patch](metal-packed-positions.patch).

For validation, the two Metal builds ran 300 steps each on paper shortening, assembly, standard disassembly and a 1,560-bead tube. Across two replicas per case and 30 saved frames, the largest absolute differences were 0.00003052 nm in position and 0.000007689 rad in angle. Nucleotide-state files matched in each pair.

The next CUDA idea worth testing on Metal is the exact neighbor search that skips groups of eight beads when their entire axial interval lies outside the cutoff. It preserves candidate order as the tip peels. On CUDA this shipped together with a block-wide displacement vote and specialization for the paper preset. The measured 12.0% gain covers that combination. An M4 test should time neighbor pruning on its own and account for the scratch memory required for the bounds. [CUDA kernel experiment](cuda_paper_kernel.md).
