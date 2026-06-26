# Increment 3 — R-summary profile findings (the measurement gate)

**Date:** 2026-06-17
**Method:** `profiling/rsummary-standalone.sh` (standalone in-image R step, host `analysis_scripts` bind-mounted, against the staged 60-SNP / ~19-tag-region input) under serial `Rprof(line.profiling=TRUE)` via `profiling/rprof-rsummary.R` (`COLOC_CORES=1`, `options(keep.source=TRUE)`).
**Harness validated:** the standalone run reproduces the staged golden byte-for-byte on all 25 text outputs (plots excluded, as in `annot-equiv-check.sh`) → faithful replica.
**Serial wall-clock:** 790s un-profiled; 1096s sampled under line-profiling (~40% Rprof overhead).

## Verdict: PLOTTING-BOUND → honesty escape-hatch fired → STOP, do not rewrite

The R summary's cost is dominated by **ggplot2/grid heatmap rendering + `dev.off()` device flushes**, which the byte-exact + plot-appearance constraints forbid changing (and which `annot-equiv-check.sh` does not even gate). The data-prep hotspots are tiny and scattered. **No byte-exact data-prep change meaningfully moves the wall-clock.** The original plan target (the dead `analyze_fantom5_eqtl_overlap:245`) and the QA-corrected target (`analyze_fantom5_eqtl_chromHMM_overlap:443`) are both non-issues — `:443` is 4.7s (0.43%).

## Where the time goes (serial, by line self-time)

| line | self s | % | what it is |
|---|---|---|---|
| `analyze_roadmap_chromhmm:200` | 223.1 | 20.4 | `print(ggplot+geom_tile)` per-chromHMM-state heatmap (inside the `:186` `for(this_s ...)` loop, ~15 states) |
| `analyze_roadmap_chromhmm:216` | 123.2 | 11.3 | `dev.off()` flush for those heatmaps |
| `analyze_fantom5_eqtl_chromHMM_overlap:52` | 60.5 | 5.5 | `print(ggplot+geom_tile(fill=factor(support)))` heatmap |
| `:143` | 58.6 | 5.4 | `print(ggplot+geom_tile(fill=factor(merged_hmm_support)))` |
| `:118` | 57.6 | 5.3 | `print(ggplot+geom_tile(...))` |
| `:87` | 44.1 | 4.0 | `print(ggplot+geom_tile(...))` |
| `:168` | 41.2 | 3.8 | `print(ggplot...)` (present-tissues subset) |
| `:193` | 40.9 | 3.7 | `print(ggplot...)` |
| `:915` | 39.3 | 3.6 | `dev.off()` flush |

These 9 plot lines alone ≈ **688s (~63%)**. By function, self-time piles into `.External`/`grid.Call.graphics`/`grid.Call`/`grid.newpage`/`fetch_ggproto`/`set.gpar` (the render path) and `factor` (191s — largely `geom_tile(aes(fill=factor(...)))` rebuilding factors per render). `roadmap:167` (12s) is another full `print(ggplot)` heatmap.

## Data-prep tail (the only non-plot hotspots — all small)

| line | self s | % | what it is |
|---|---|---|---|
| `analyze_eqtl_overlap:45-46` | ~21 | ~2 | `ddply(eqtl_overlap_df, uniq_snp_cols, \(x) apply(..., paste, collapse=","))` unique-SNP collapse |
| `analyze_fantom5_eqtl_chromHMM_overlap:448` | 4.7 | 0.4 | the `:443` per-row loop's inner `ddply` (the planned target — negligible) |
| various `ddply(... summarize ...)` group-collapses | single-digit s each | — | roadmap `enh_nums_per_*`, etc. |

Even optimizing every non-plot line perfectly (`ddply`→data.table, Tier-B byte-risk) would recover ~5% of the R step — within run-to-run noise on a shared box, and not byte-exact-safe.

## Parallel (production) picture

At `COLOC_CORES=12`: wall-clock ≈ max(Wave-1 blocks) + serial(Wave-2). The longest Wave-1 block is **Roadmap (~433s profiled)**, ~346s of which is the per-state heatmap loop + its `dev.off`. Wave-2 (chromHMM, ~403s) is ~342s plotting. So ~90% of the production R-summary wall-clock is heatmap rendering in these two blocks.

## The only real lever (out of this increment's byte-exact charter)

The single biggest lever is the Roadmap **per-state heatmap loop** (`:186`, ~346s rendering ~15 independent heatmaps serially): it could be parallelized across cores (each fork renders its own PNG; same data → visually identical plots, though PNG bytes differ run-to-run regardless of code). This is **plot-render parallelization**, not byte-exact data-prep: plots are not byte-gated, so verification would be visual/appearance diff, not the byte gate; and it perturbs the Increment-1 mclapply structure. It needs its own design + appearance verification and is explicitly outside this increment's scope. Surfaced to the user.
