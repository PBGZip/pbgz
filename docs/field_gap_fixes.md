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

## 2. OPTION long tag values on coder_fc (fixed)

Per-block OPTION breakdown on OG44 showed the gap is in the value streams, not
the sequence table:

```text
blocks 1661, per-tag 1659 / combined 2
sidx 1,954,995   tidx 0   values 72,798,676   derived 0
```

Forcing the combined layout was worse (OPTION 76,975,696), so layout choice was
not the issue.  The per-tag value streams only ever tried BWT_CM; long values
(MD:Z etc.) compress better on coder_fc.  Added an FC trial on the winning
per-tag representation (typed/text/delta), keeping the smaller.

| file | OPTION old | before | after |
|---|---:|---:|---:|
| SRR1204454 | 3,470,105 | 3,671,282 | 3,341,291 |
| ctvt_5T1 | 157,452,176 | 156,804,919 | 156,804,233 |
| OG44 | 72,679,029 | 74,753,003 | 74,415,557 |
| SRR11303786 | 29,651,775 | 29,607,606 | 27,577,343 |

File-level after both fixes:

| file | old ratio | before | now | delta |
|---|---:|---:|---:|---:|
| SRR1204454 | 65.8563 | 66.7618 | 66.7186 | +0.8623 |
| ctvt_5T1 | 39.2032 | 39.2720 | 39.2446 | +0.0414 |
| OG44 | 57.4395 | 57.5643 | 57.5414 | +0.1019 |
| SRR11303786 | 35.8307 | 35.8728 | 35.8100 | -0.0207 |

SRR113 is now smaller than the old binary.  OG44 and SRR113 decode checksums
match the source.

## 3. SEQ consensus squash on coder_fc (fixed)

The block-local consensus (`SEQ_SELFREF`, packed 2 bits/base) was hard-coded to
BWT.  Trial FC vs BWT on a bounded sample and keep the smaller.  Also confirmed
that the legacy-vs-split layout is *not* the SRR gap: forcing the legacy merged
layout changed the file by only -2,322 B.

| file | SEQ before | SEQ after | total gain |
|---|---:|---:|---:|
| SRR1204454 | 139,924,622 | 139,795,939 | -128,070 |
| ctvt_5T1 | 362,450,954 | 362,446,530 | -4,351 |
| OG44 | 66,202,841 | 66,199,273 | -3,524 |
| SRR11303786 | 616,711,771 | 616,711,771 | 0 (reference usable) |

## Final after the three fixes

| file | old ratio | now | delta | old time | new time |
|---|---:|---:|---:|---:|---:|
| SRR1204454 | 65.8563 | 66.7010 | +0.8447 | 25.39 | 18.4 |
| ctvt_5T1 | 39.2032 | 39.2447 | +0.0415 | 179.86 | ~162 |
| OG44 | 57.4395 | 57.5412 | +0.1017 | 76.66 | 78.6 |
| SRR11303786 | 35.8307 | 35.8102 | -0.0205 | 100.39 | 76.7 |

SRR113 is smaller than the old binary; ctvt and OG44 are within 0.04 / 0.10 pp.
All decode checks (`samtools checksum -a`) pass.

## Remaining, not yet certain

- SRR1204454 SEQ +3.88 MB: consensus quality and block grouping, not layout or
  coder choice; highest risk.
- OG44 OPTION +1.74 MB: per-tag value coding is already trialled on BWT and FC;
  the rest is intrinsic to splitting values per tag instead of the old single
  SAM-style value stream.  Forcing combined was worse (76.98 MB).
- Run-to-run drift of ~0.01 pp remains on tag-heavy files because the tag-layout
  warm-up updates depend on worker completion order.
