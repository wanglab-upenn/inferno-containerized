# Plot-skip toggle (`INFERNO_PLOTS=on|off`) — findings  [SP1, Phase A]

**Date:** 2026-06-24
**Lever class:** wall-clock reduction by *removing work*; core-count-independent (helps every box, most on a low-core/low-RAM deployment box).
**Branch:** `plot-skip-toggle`.
**Scope:** Phase A = COLOC + lncRNA scripts. Phase B (annotation `Rscript_run_full_analysis.R` + `analyze_*_function.R`) and SP2 (lncRNA plot parallelization) are separate, follow-on efforts.

## What plotting costs (measured)

Instrumented full run (IBD, `COLOC_CORES=12`, ~2720 s pipeline) via `profiling/plotprof-rprofile.R`
(wraps the graphics-device lifecycle through `R_PROFILE_USER`) + `profiling/plotprof-aggregate.sh`:

| script | figures | plotting wall-time | nature |
|---|--:|--:|---|
| lncRNA (`lncRNA_gtex_correlation.R`) | 357 | **170 s** | serial (1 pid) |
| COLOC (`gtex_gwas_colocalization_analysis.R`) | 47 | **145 s** | serial (1 pid) |
| annotation (`Rscript_run_full_analysis.R` + `analyze_*`) | 470 | 846 s summed / 23 pids → ~300–370 s wall | parallel (Inc-3 mclapply) — **Phase B** |

**874 figures, ~615–685 s of wall-clock = ~24–26 % of the pipeline** — the bulk of the previously
"unaccounted" phase-breakdown block. **Phase A targets the ~315 s serial COLOC+lncRNA share**, which
is core-count-independent (so an even larger fraction on a low-core box). The plots are NOT in the
202+4750 deliverable; the result tables are.

## The change

`INFERNO_PLOTS=on|off` (default `on`), read once per script → `MAKE_PLOTS <- INFERNO_PLOTS != "off"`.
Every figure goes through a `make_graphic(name,…); <plot code>; dev.off()` span; a deterministic
transform (`profiling/gate-plots.awk`) wraps each span in `if(MAKE_PLOTS){ … }` — **47 spans in COLOC,
24 in lncRNA** (the 24 lncRNA span-*sites* sit inside per-lncRNA / per-tissue loops, so they emit the
357 figures counted above; COLOC's 47 sites are mostly one-off summary plots → 47 figures). Gating only the device-drawing spans is byte-safe by construction (no result-table side
effect lives inside a span — verified across all 71), and `on` (MAKE_PLOTS=TRUE) runs byte-identically
(the braces are transparent). No INFERNO.py change: `INFERNO_PLOTS` is set via `docker -e` and inherited
by every child `Rscript`. Not covered: the dormant locuszoom branch (`plots/locuszoom_plots/`, gated by
`locuszoom!="NONE"`, off in all canonical runs) — it is a `system2(locuszoom,…)` call, not a
`make_graphic` figure, so it is irrelevant to the gate and the 0-file checks.

## Gates / results

- **Unit (mechanism):** `profiling/plot-skip-toggle-unit.R` — 7/7 PASS in-image (toggle parse + `MAKE_PLOTS`).
- **COLOC equiv A/B** (`profiling/equiv-check.sh`, vs a pre-change golden of 7382 `full_results`):
  - `INFERNO_PLOTS=on` → **`EQUIVALENCE OK`** (aggregated summaries + all 7382 `full_results`
    byte-identical to the pre-change image — cross-version proof the wrap didn't perturb COLOC tables).
  - `INFERNO_PLOTS=off` → **`EQUIVALENCE OK`** (tables byte-identical) **and 0 COLOC plot files**
    (`gtex_gwas_colocalization_analysis/plots/` empty). (Note: the equiv-check run also produces ~130
    *annotation* plots under `analysis_results/*` — ungated Phase B — so the 0-file check must be scoped
    to the COLOC plot tree, not `*/plots/*` broadly.)
- **Full oracle** (`scripts/validate-advanced.sh`, both warm):
  - `INFERNO_PLOTS=off` → **`VALIDATION PASSED`** (202 COLOC + 4750 lncRNA exact), **0** COLOC+lncRNA plot
    files, pipeline **2190.42 s**.
  - `INFERNO_PLOTS=on` (default) → **`VALIDATION PASSED`** (202+4750 exact), **404** plot files (full set
    = 357 lncRNA + 47 COLOC), pipeline **2563.28 s**.
  - **Reclaimed: 372.86 s (~14.5 %)** off-vs-on, both warm — above the ~315 s estimate (the 404 file
    writes go too). Tables byte-exact in both modes.

  GOTCHA (caught during validation): `scripts/validate-advanced.sh` does NOT clear `_analysis/example-ibd/out`
  (only `equiv-check.sh` wipes its out dir). So a first off-run showed 404 "plots" — they were STALE from a
  prior on-run, not off output. The 0-plot check must clear the COLOC+lncRNA `plots/` dirs before the off
  run (or count a freshly-cleared dir). With that, off writes exactly 0.

## Honest perf

A **wall-clock** lever that *removes* the serial COLOC+lncRNA plotting — measured **372.86 s** (off 2190 s
vs on 2563 s, both warm), independent of cores — so its share grows on a low-core box. It does not touch result tables (byte-exact both modes) and is
opt-in (`on` is the unchanged default). The bigger annotation plotting block (~300–370 s, already
parallelized) is Phase B; keeping all figures fast on a multi-core box is SP2 (lncRNA parallelization).
