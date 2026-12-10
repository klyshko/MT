# Measured CUDA throughput

Paper disassembly: 1,014 beads per replica; 200 ps steps; output every 250,000 steps.
A replica-step advances one trajectory by one integration step.

| GPU | Batch | Steps/s per replica | Million replica-steps/s | Est. $/billion replica-steps |
|---|---:|---:|---:|---:|
| L4 | 58 | 56,941 | 3.30 | 0.073 |
| L40S | 142 | 114,146 | 16.21 | 0.036 |
| H100 | 132 | 86,756 | 11.45 | 0.107 |
| B200 | 148 | 84,632 | 12.53 | 0.169 |
| RTX-PRO-6000 | 188 | 114,080 | 21.45 | 0.046 |

RTX PRO 6000 / 188 is the maximum-throughput recommendation. L40S / 142 is the
lower-cost-per-step alternative. Repeated long-run medians are used for RTX and L40S;
the other GPUs retain the earlier cache=2 baseline, using a one-million-step run at their full-SM batch.
Only RTX and L40S were remeasured after the full shared-state optimization. Costs are estimates
using GPU plus two CPU cores and 4 GiB RAM at the captured Modal rates.
Build time, startup, storage, and egress are excluded. See [raw data and validation](cuda_summary.json).
