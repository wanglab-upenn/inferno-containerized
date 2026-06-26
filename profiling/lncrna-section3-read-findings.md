# lncRNA §3 read — profile findings (the measurement gate)

**Date:** 2026-06-23
**Method:** Full-scale serial op-timer. Instrumented copy
`profiling/lncRNA_gtex_correlation.prof3.R` (the production script with per-op `proc.time()`
accumulators wrapped around each §3 sub-operation, then `quit()` after §3 — so the run is
§1–§3 only, ~7 min, not the full ~35-min script). Driver `profiling/run-lncrna-prof3.sh`:
full GTEx expression corpus + the real coloc summaries from the last e2e run, in-image
(`inferno-advanced:dev`), R 3.6.3. 40 colocalized lncRNAs across 34 tissues / 16 classes
(matches the known global count). Container wall = 423 s.

## Result — §3 op-mix (§3 wall = 418.3 s; 14 chromosomes have hits)

| op | s | % |
|---|---:|---:|
| **`read.table`** | **347.7** | **83.2** |
| `t(data.matrix(...))` matrix build | 28.9 | 6.9 |
| nonexpressed-gene filter (`apply(., 2, all==0)` + subset) | 28.3 | 6.8 |
| per-(chr×tissue) nonexpressed `apply` (`tiss_apply`) | 12.0 | 2.9 |
| PC `read.table` | 1.0 | 0.2 |
| lncRNA-vector pull | 0.0 | 0.0 |
| residual `lm` | 0.1 | 0.0 |
| SUM(measured) | 418.0 | |

`n_chr_with_hits = 14`, `n_tissue_iters = 224` (14 × 16 classes), `n_resid_lm = 70`.

## Headline

§3 is **read-bound: `read.table` is 83.2%** of the step. §3 reads 14 full per-chromosome
expression files **serially** (chr1 = 462 MB, **8,555 sample columns**; chr21 = 718 gene rows)
via `read.table` — parsing every gene × every sample into a data.frame — purely to extract the
40 lncRNAs' own rows (a handful per chromosome) and their tissue residuals. The full matrix is
needed in §4 (every gene is a correlation target) but **not** in §3.

This **inverts the naive expectation** that §3's reported "401 s" was mostly the residual `lm`
or the tissue `apply`: those are 0.0% and 2.9%. It also differs from §4, where `read.table` is
only 3.7% — because §4's read is **parallel** (mclapply over 24 chrs) while §3's is **serial**,
and §4 needs the whole matrix anyway.

## Lever: row-prefilter the read (Lever D)

Read only the lncRNA gene rows (`awk` keeps header + rows whose Description ∈ the chr's target
set), same `read.table` parser. The matrix becomes tiny, so read + matrix + nonexpr + tiss_apply
(~417 of 418 s) all collapse. Byte-identical (keep *every* matching row so `!duplicated` picks the
same first occurrence; `drop=FALSE` on single-column subsets). **Core-count-independent** — it
removes work rather than spreading it, so it holds on the low-resource deployment box.

**Expected §3 ≈ 418 s → ~20–30 s (~15×); ≈ 390 s (~7%) off the ~5,790 s pipeline.**

Rejected alternatives (see design §7): merging §3 into §4 (impossible — §4 needs all 40 vectors,
cross-chromosome); parallelizing §3 (~3.5×, evaporates on low cores); `fread` (byte-parse risk).

## Realized result

`LNCRNA_READ=auto` (prefilter), `COLOC_CORES=12`, full 202+4750 oracle (2026-06-23): §3
**402.9 s → 61.9 s (~6.5×)** — directly comparable, same oracle `lncRNA_corr_summary.txt` (the
prior full-read run's line vs this run's prefilter line); cf. the 418 s prof3 standalone baseline.
**202 COLOC + 4750 lncRNA byte-identical** (`VALIDATION PASSED`); `lncrna-equiv-check.sh`
`EQUIVALENCE OK` in BOTH `prefilter` and `full` modes (the `full` path = `main` + the no-op
`drop=FALSE`). ~341 s off the pipeline (~6% of the 5,790 s cold baseline). Core-count independent.
Unit gate: `profiling/lncrna-section3-read-unit.R`.

**Honest perf:** the realized ~6.5× is below the ~15× design estimate because §3 is now
**disk-scan-bound**, not parse-bound — the `awk` prefilter still streams the full ~2.5 GB of
per-chromosome files sequentially, so what was eliminated is the `read.table` *parse* (the bulk of
the old ~348 s read), while the sequential read (~62 s) remains. Next lever: parallelize the `awk`
scans over chromosomes, or share §4's parallel read.
