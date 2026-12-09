# BAM field-gap fixes (new vs old binary, l5)

Ranked by certainty of gain. Applied one at a time.

## 1. RNEXT (fixed)

Old RNEXT text (`=` / `*` / chrom name) compressed better than the new
delta-varint of the mate reference id:

| file | old dst | new before | new after |
|---|---:|---:|---:|
| SRR1204454 | 3,666 | 3,952 | 2,584 |
| ctvt_5T1 | 5,483,716 | 7,121,968 | 5,398,416 |
| OG44 | 544,257 | 722,772 | 512,297 |
| SRR11303786 | 32,419 | 34,994 | 22,889 |

Implementation: per block, trial three encodings and keep the smallest:

- `varint-delta`: existing mate-ref delta stream;
- `diffexc`: store only records whose `nextRefId != refId`, as
  `(record delta, nextRefId)` pairs (typical paired data is mostly `=`);
- `const`: all records share one mate ref (typical single-end `*`).

Decode is selected by the per-block `mode`; all four files pass
`samtools checksum -a` source == decoded.

File-level effect:

| file | old ratio | before | after | gain |
|---|---:|---:|---:|---:|
| SRR1204454 | 65.8563 | +0.9055 | +0.9054 | ~0 |
| ctvt_5T1 | 39.2032 | +0.0688 | +0.0415 | -0.0273 |
| OG44 | 57.4395 | +0.1248 | ~+0.115 | -0.010 |
| SRR11303786 | 35.8307 | +0.0421 | +0.0421 | ~0 |

(OG44/RUN totals move by ~0.15MB run to run because the tag-layout warm-up is
still partly completion-order dependent; the RNEXT byte saving itself is
210,475 B.)

## Next by certainty

2. OG44 OPTION (+2.07 MB): structural tag-value/layout gap, not just layout
   choice. Needs a component breakdown before changing code.
3. SRR1204454 SEQ (+4.00 MB): consensus/squash and match stream; largest
   absolute gap and highest risk.
