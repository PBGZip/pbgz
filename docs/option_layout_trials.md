# BAM archive OPTION tag-layout trial records

All numbers are `delta = new_ratio - old_ratio` in percentage points at level 5
(lower is better; 0 = same size as the old binary). Times are seconds for the
new binary; old-binary times in parentheses where relevant.

Test files:

| key | file | old time |
|---|---|---:|
| SRR | SRR1204454_subreads.sorted.bam | 23.6s |
| ctvt | ctvt_5T1.sorted.bam | 181.5s |
| OG44 | OG44.150bp.1.T2T-v2.0.final.2G.bam | 77.6s |
| SRR113 | SRR11303786_subreads.sorted.bam | 100.0s |

Block counts at l5 (`readsPerBlock=10000`, base cap `5M`): SRR ~153,
SRR113 ~1043, OG44 ~16608, ctvt ~14625.

## Recorded variants

### A. Baseline: samples at 1 / 8 / 32 / 128, last sample wins, stop

| file | delta | time |
|---|---:|---:|
| SRR | +0.9382 | 16.9s |
| ctvt | +0.0688 | 161.5s |
| OG44 | +0.1259 | 76.3s |
| SRR113 | +0.0421 | 76.9s |

### B. A + re-check every 128 blocks

| file | delta | time |
|---|---:|---:|
| SRR | +0.9382 | 16.9s |
| ctvt | +0.0688 | 161.8s |
| OG44 | +0.1248 | 74.8s |
| SRR113 | +0.0421 | 77.1s |

### C. Per-block trial (reference, rejected for time)

| file | delta | time |
|---|---:|---:|
| SRR | +0.9025 | 17.8s |
| ctvt | +0.0685 | 174.1s |
| OG44 | +0.1304 | 79.9s |
| SRR113 | +0.0098 | 78.7s |

### D. Geometric early 1/2/4/8/16/32/64/128 + every 128, last wins

| file | delta |
|---|---:|
| SRR | +0.9218 |
| ctvt | +0.0714 |
| OG44 | +0.1248 |
| SRR113 | +0.0421 |

### E. First-K consecutive blocks (last wins) + every 128

| K | SRR delta | SRR113 delta |
|---:|---:|---:|
| 4 | +0.9540 | +0.0421 |
| 8 | +0.9067 | - |
| 16 | +0.9069 | - |

Note: a rebuilt equivalent of K=8 gave +0.9540 / +0.0411, i.e. the
sample-count warm-up is sensitive to worker completion order.

### F. Aggregate warm-up (sample count) + every 128

| K | SRR delta | ctvt | OG44 | SRR113 |
|---:|---:|---:|---:|---:|
| 8 | +0.9069 | +0.0688 | +0.1248 | +0.0343 |
| 16 | +0.9068 | - | - | - |
| 32 | +0.9068 | - | - | +0.0390 |
| 4 | +0.9540 | - | - | +0.0421 |

Same thread-order sensitivity as E.

### G. Deterministic aggregate warm-up by absolute block id 1..K, then stop

| K | SRR delta | ctvt | OG44 | SRR113 |
|---:|---:|---:|---:|---:|
| 8 | +0.9539 | - | - | +0.0421 |
| 64 | +0.9055 | - | - | +0.0421 |
| 128 | +0.9029 | +0.0688 | +0.1320 | +0.0379 |
| 256 | - | - | - | +0.0531 |

K=128 is reproducible (SRR +0.9029; the file has only ~153 blocks, so 128
blocks trial both layouts and the aggregate is close to the per-block result).

### H. Stride sampling with aggregate

`decideLayout = (blockId % 16 == 1)`, sticky = running aggregate.

| file | delta | time |
|---|---:|---:|
| SRR | +0.9539 | 17.5s |
| SRR113 | +0.0617 | 78.2s |

### I. Stride sampling with local winner

`decideLayout = (blockId % 16 == 1)`, sticky = that block's own winner.

| file | delta | time |
|---|---:|---:|
| SRR | +0.9530 | 17.6s |
| SRR113 | +0.0338 | 76.1s |

### J. Warm-up window sweep: K = 32 / 64 / 128

Variant G (absolute block ids 1..K, aggregate, then locked). One run per
cell; SRR/SRR113 for K=64 and all K=128 cells were recorded in earlier runs of
the same decision logic.

| K | SRR | ctvt | OG44 | SRR113 | sum |
|---:|---|---|---|---|---:|
| 32 | +0.9068 / 17.8s | +0.0688 / 162.0s | +0.1248 / 74.1s | +0.0421 / 75.7s | 1.1425 |
| 64 | +0.9055 / 18.1s | +0.0688 / 162.2s | +0.1248 / 75.2s | +0.0421 / 76.5s | **1.1412** |
| 128 | +0.9029 / 18.2s | +0.0688 / 162.6s | +0.1320 / 76.6s | +0.0379 / 78.6s | 1.1416 |

Time increase vs the old binary (seconds, negative = faster):

| K | SRR | ctvt | OG44 | SRR113 |
|---:|---:|---:|---:|---:|
| 32 | -5.8 | -19.5 | -3.5 | -24.3 |
| 64 | -5.4 | -19.3 | -2.4 | -23.5 |
| 128 | -5.3 | -18.9 | -1.0 | -21.4 |

K=64 has the best sum: it matches K=128 on ctvt and is only 0.003 pp behind on
SRR, while keeping OG44 at +0.1248 instead of +0.1320 and finishing 1.4-2.1 s
sooner on OG44/SRR113. K=32 is close and slightly faster, but a bit worse on
SRR. K=64 is the chosen window.

## Conclusions

1. The tag layout genuinely varies block to block. A single file-level layout
   loses about 0.03 pp on SRR and 0.03 pp on SRR113 versus per-block trial.
2. Sampling only the first few blocks (K=8) locks a layout that is wrong for
   most of SRR (+0.954). Early blocks are not representative of the file.
3. Aggregate over the first 128 blocks (variant G, K=128) is the best
   deterministic non-per-block result with complete 4-file data:

   | | SRR | ctvt | OG44 | SRR113 |
   |---|---:|---:|---:|---:|
   | G (K=128) | +0.9029 | +0.0688 | +0.1320 | +0.0379 |
   | A (baseline) | +0.9382 | +0.0688 | +0.1259 | +0.0421 |

   Net improvement over the 4 files: -0.033 pp; ctvt time unchanged; all times
   still below the old binary.
4. A larger early window does not keep helping (K=256 makes SRR113 worse,
   +0.0531), and spread/stride sampling is worse on SRR.
5. Chosen implementation: variant G with K=64 (front-loaded, deterministic,
   aggregate, then locked). Variant C (per-block) remains the ratio ceiling but
   is not used because of its tag-encode cost on ctvt/OG44.
