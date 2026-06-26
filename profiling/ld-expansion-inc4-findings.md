# Increment 4 — LD-expansion profile findings (the measurement gate)

**Date:** 2026-06-17
**Method:** `KG_PROFILE=1`-gated cumulative timers in `expand_ld_snps` (env-gated; zero output change when unset). 60-region IBD input, `COLOC_CORES=12`, `KG_READ=scan` (the unmodified pure-Python scan path). Both chromosome-processing blocks (the in-loop "flush previous chr" and the after-loop "flush final chr") are instrumented.

## Result

```
KG_PROFILE: gzip-scan=330.5s plink=4.9s
```

| component | seconds | share |
|---|---|---|
| per-chromosome 1000G VCF **gzip scan** (`gzip.open` full-file read) | **330.5** | **98.5%** |
| **plink** `--r2` subprocess calls (the LD math) | 4.9 | 1.5% |

## Verdict: PROCEED with the tabix read-swap

The gzip scan is **overwhelmingly** the cost (98.5%); plink is negligible (1.5%). This is the *inverse* of Increment 3 (where ggplot rendering dominated and the data-prep target was a no-op) — here the hypothesized lever is the real one. `expand_ld_snps` reads the *entire* per-chromosome VCF (the EUR corpus is ~2.6 GB / 24 files) to collect the variants within ±500 kb (`ld_check_area=500000`) of each tag SNP; replacing that full scan with `tabix` range reads over each SNP's window reads kilobytes instead of the whole chromosome. The escape-hatch (plink-bound → defer) does **not** fire.

**Decision:** build the `.tbi` index tool (Task 2) and the Approach-A source-swap (Task 3). plink (4.9 s) is untouched. The expected win is the near-complete elimination of the 330 s scan; the swap is byte-exact (verified by the `ld_expansion/` byte gate at 4-region + 60-region scale).
