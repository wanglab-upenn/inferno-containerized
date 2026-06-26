# COLOC profiling & equivalence gates

Instrumentation and bit-exact gates for the GTEx colocalization step. This directory holds two
eras: the **pre-refactor profiling** that established the bottleneck (provenance), and the
**post-refactor gates** that proved the Tier-0 optimization preserves results exactly.

## What the profiling found (and what shipped)

The hot loop was **I/O-bound** — repeated gzip decompression, not the `coloc.abf` statistics:

| Operation | Measured |
|---|---|
| Decompress one chr22 GTEx tissue file (88 MB → 4.6M rows) | ~2.4 s |
| One `coloc.abf` call (500–5000 SNPs) | 4–19 ms |
| Decompression share of COLOC wall-clock (in-situ, 6-region run) | **85.9 %** (the `read_eqtl` full-file re-scan alone = 77 %) |
| Observed file re-read factor | mean 4.0×, max 8× |

The old loop re-decompressed each per-chr·tissue file **once per region** (`read_eqtl` did a full,
no-early-exit scan). **Tier-0 fix (shipped):** read each chr·tissue file **once** (`data.table::fread`,
loop inversion) and parallelize over **`(chromosome, tissue)`** tasks. Result on the 60-region IBD run
(24 cores): COLOC phase **~30 min vs ~9.3 h — 18.7×**, **202 genes bit-exact**, **~3.2 GB/fork** peak
RSS. See `docs/superpowers/specs/2026-06-11-coloc-performance-tier0-design.md` and the matching plan.

## Current gates (post-refactor — use these)

- **`equiv-check.sh`** — the bit-exact inner gate. Runs the image on 4 scoped regions (chr1 ×2 for
  re-read, chr6 MHC + non-MHC for flip/LD + the long pole) and diffs the per-gene coloc `*_summary.txt`
  posteriors against a saved golden reference. `bash equiv-check.sh golden` saves the reference from
  the current image; `bash equiv-check.sh check` diffs a candidate. `EQUIVALENCE OK` = byte-identical.
  Honors `COLOC_CORES` and `COLOC_PROFILE` (forwarded into the container).
- **`find_genes_unit.R`** — proves the in-memory `find_genes_first_run()` reproduces the original awk's
  **early-exit** (first-contiguous-run + `sort -u`) at a multi-allelic position, for both the single-id
  (primary/flip) and multi-id (LD) patterns — the one place a naive `%in%` would over-capture. Run:
  `docker run --rm -v /mnt/ssd1/inferno/data:/data:ro -v "$PWD/profiling/find_genes_unit.R":/u.R:ro --entrypoint Rscript inferno-advanced:dev /u.R`
- **Built-in RSS instrumentation** — the production `gtex_gwas_colocalization_analysis.R` emits a peak
  `VmHWM` row per `(chr,tissue)` task when `COLOC_PROFILE` is set, to
  `…/tables/gtex_coloc/_rss_<pid>.tsv` (schema: `RSS  chr  tissue  vmhwm_kb`). Side-channel; off by
  default; verified not to perturb output (equiv-check under `COLOC_PROFILE=1` = 0 diffs).

## Pre-refactor profiling kit (provenance — established the bottleneck)

These measured the **old** multi-pass decompression structure and are kept for provenance. They are
**not** re-synced to the refactored script **by design**: the refactor *eliminated* the multiple
per-region `zcat` passes (`find_genes`/`find_genes_flip`/`find_genes_ld`/`read_eqtl`) they instrument —
there is now a single `fread` per `(chr,tissue)`, so there is nothing left to re-pass-profile. Use the
git history (and the COLOC phase wall-clock printed by any run) to compare against the baseline.

- `gtex_gwas_colocalization_analysis.instrumented.R` — the **pre-refactor** production script with
  `.prof_decomp`/`.prof_coloc` timing inserts (gated by `COLOC_PROFILE`; emits `_profile_<pid>.tsv`).
- `run-coloc-profile.sh` — bind-mounts that instrumented copy over the in-image script and runs the IBD
  command into a separate `out-profile/` dir.
- `analyze-profile.R` — aggregates `_profile_<pid>.tsv` (decompress-vs-coloc ratio, per-pass/per-chr
  cost, re-read factor, Tier-0 projection).

### Legacy `_profile_<pid>.tsv` schema

`kind  pid  chr  region  tissue  pass  compressed_bytes  decompress_sec  n_genes  n_eqtl_rows  coloc_sec  n_coloc_calls`
(`kind=DECOMP` per `zcat` pass; `kind=COLOC` per `(chr,region,tissue)`.)
