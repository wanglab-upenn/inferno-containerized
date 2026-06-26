# lncRNA §4 rank-hoist — profile findings (the measurement gate)

**Date:** 2026-06-18
**Method:** Full-scale per-chromosome op-timer. Instrumented copy
`profiling/lncRNA_gtex_correlation.prof2.R` (each §4 mclapply worker writes its own per-op
wall-times + gene count to a per-chr side TSV — fork-safe, so we profile at PRODUCTION
parallelism, not forced serial). Driver `profiling/run-lncrna-prof2.sh`: full GTEx expression
corpus + the real coloc summaries from the last e2e run, `COLOC_CORES=12`, `LNCRNA_PROF2=1`.
40 colocalized lncRNAs across 34 tissues / 16 classes (matches the known global count).

## Result — §4 op-mix (summed op-CPU = 15,112.7 s across 24 chrs)

| op | CPU s | % |
|---|---:|---:|
| **xtissue spearman `cor`** | **6,986.4** | **46.2%** |
| **xtissue partial cor** (mostly the spearman one) | **4,384.4** | **29.0%** |
| tspec apply-lm (per-gene `lm`) | 2,056.1 | 13.6% |
| tspec spearman `cor` | 849.0 | 5.6% |
| read.table | 553.9 | 3.7% |
| xtissue **pearson** `cor` | 188.8 | 1.2% |
| gene_resids lm / partial-resid lm / tspec pearson | ~94 | 0.6% |

**Headline:** spearman is **~37× more expensive than pearson for the identical call shape**
(6,986 s vs 189 s). Cause is pure redundancy — `cor(x, M, "spearman")` **re-ranks the entire
gene matrix `M` on every one of the 40 lncRNAs** (and R's spearman loop even re-ranks the lncRNA
vector once per gene column). Spearman ranking is **~77% of §4 CPU**, almost all redundant.
`read.table` is only 3.7% → `fread` is NOT worth it (escape-hatch on the read lever fires).

## The tail — confirmed, but load-balance is NOT the lever at 12 cores

- makespan = **1,429.8 s**; **chr1 wall = 1,429.2 s** = essentially the entire makespan.
  The other 11 cores finish their chromosomes and idle. chr1 is the tail, as predicted from
  gene counts (chr1 = 4,981 expressed genes, biggest by far).
- implied parallel speedup = summed-CPU / makespan = 15,112.7 / 1,429.8 = **10.57× on 12 cores**.
- **BUT** chr1's intrinsic CPU (≈ 1,418 s) already exceeds the perfectly-balanced per-core share
  (15,112.7 / 12 = 1,259 s). So finer-grain parallelism alone would only shave ~12% at 12 cores.
  The real prize is the **compute redundancy**, which shrinks every chromosome's CPU (including
  chr1's) — after which the tail shrinks proportionally.

## Hidden cost (bonus)

Full-script wall = 2,084 s; §3 read = 401 s; §4 makespan = 1,430 s → **§1–2 setup + §5–§7
per-lncRNA plotting ≈ 253 s**. Modest; not a target this increment (parallelizable later, à la
Increment 3 if ever material).

## Byte-identity probe (the design de-risk — synthetic NA-free data, in-image R 3.6.3)

R computes spearman as rank-then-pearson through the same `C_cor` path, and `lm` is `lm.fit` on
`model.matrix`. Probed all three replacements with `identical()`:

```
L1a pairwise-spearman   == cor(rank(x), rankM, use="all.obs",   "pearson") : TRUE  maxdiff=0
L1a pairwise-spearman   == cor(rank(x), rankM, use="everything", "pearson") : TRUE  maxdiff=0
L1b everything-spearman == cor(rank(x), rankM_keep, use="everything","pearson"): TRUE maxdiff=0
L2  per-gene lm resids  == lm.fit(shared X, Y)$residuals                     : TRUE  maxdiff=0
```

All bit-identical (`maxdiff = 0`). The production gate re-confirms on real data + the full oracle.

## Verdict: PROCEED — Approach A + tissue-apply-lm

Hoist the spearman ranking (rank each gene matrix once per chr/class, reuse across the 40 lncRNAs)
and vectorize the tissue-specific per-gene `lm` to one `lm.fit` on the shared PC design. Together
they attack ~90% of §4's CPU. Pure compute reduction (parallelism unchanged). Byte-identical by
construction (R's own spearman = rank→pearson, lm = lm.fit). **Expected §4 ≈ 1,437 s → ~370 s
(~3.9×); ~1,070 s off the 5,790 s pipeline (~18%).**
