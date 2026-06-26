# COLOC parent-RAM trim (`COLOC_TRIM`) — findings

**Date:** 2026-06-24
**Lever class:** memory, core-count-independent (removes memory, not spread across cores → holds on a
low-RAM / low-core deployment box).
**Branch:** `coloc-parent-ram-trim`.

## What was dead weight (measured)

At the COLOC `mclapply` fork (`gtex_gwas_colocalization_analysis.R`), the parent held ~2.43 GB of
objects the canonical (locuszoom-off) path never reads, COW-inherited by every worker:

| parent object | R-resident size | only consumer |
|---|--:|---|
| `chr_ctx[[*]]$rsid_match` (per-chr GTEx-ID→rsID match tables) | **2,469.3 MB** (9,905,527 rows, 19 chrs) | the locuszoom branch (`exists("locuszoom")`-gated, OFF by default) |
| `ensembl_xref` (204,940 rows × 3 cols) | **24.1 MB** | builds `gene_name_lookup` (7.8 MB), then dead |

Measurement: `profiling/coloc-parent-mem-probe.R` (verbatim reads of both objects + `object.size`),
in `inferno-advanced:dev`, over the 19 chromosomes the IBD example's `top_snps` spans
(chr1,2,3,5–12,15–22). The canonical IBD config omits `LOCUSZOOM_PATH` → INFERNO.py passes
`locuszoom="NONE"` → `rm(locuszoom)` → `exists("locuszoom")` is FALSE → the rsID tables are pure dead
weight on every validated/deployment run.

## Why it costs more than 2.43 GB once

Static view: the rsID tables are COW-shared, so they cost ~2.43 GB physically *once*, counted in every
fork's RSS. Dynamic view (the real cost): R's garbage collector writes to SEXP headers during its mark
phase, so any forked worker that GCs dirties the COW-shared pages and copies them private — the classic
fork+gc COW-breakage. With 12 workers each doing real COLOC work (and GCing), physical pressure trends
toward `parent + N×(walked objects)`. This is exactly the "~3 GB per fork, parent-footprint-bound" note
from prior work: the per-fork footprint *is* mostly `rsid_match`.

## The change

`COLOC_TRIM=auto|keep` (default `auto`). When `auto` and locuszoom is off: skip reading/holding the
per-chr rsID tables (store `NULL` in `chr_ctx`), `rm(ensembl_xref, .first_xref)` once `gene_name_lookup`
is built, and `gc()` before the fork. `keep` reproduces the old footprint (read+hold, no rm, no gc) for
the A/B + equiv gate. Locuszoom-on runs are unaffected (`.locuszoom_on` keeps the read+hold path).

Byte-exact by construction on the canonical path: nothing reads the dropped objects there. The one
nuance (per the chosen "skip the read entirely" scope) — the rsID read's `try-error → next` chr-skip no
longer fires — never triggers canonically: the deployed `GTEX_RSID_MATCH` file is `Chr`-headed and has
all autosomes, so `read.table(pipe(awk))` returns ≥ the header and never errors. Proven by the gates.

## Realized RAM win (per-fork peak RSS, VmHWM)

Direct COLOC run (no upstream pipeline), `COLOC_PROFILE=1`, full 19-chr `top_snps`, `COLOC_CORES=4`,
`COLOC_READ=auto` (tabix) + `COLOC_FULLRESULTS=hits`, aggregated by `profiling/coloc-rss-aggregate.sh`:

| mode | forks sampled | min | median | max |
|---|--:|--:|--:|--:|
| `keep` (before) | 35 | 3182 MB | 3332 MB | 3467 MB |
| `auto` (after)  | 127 | 989 MB | 1003 MB | 1800 MB |
| **per-fork drop** | | **−2192 MB** | **−2329 MB** | −1667 MB |

Per-fork peak RSS falls from a tight ~3.2–3.5 GB to ~1.0 GB typical — a **~2.2–2.3 GB/fork reduction**,
matching the directly-measured 2,493 MB parent dead-weight. In `keep`, even the *minimum* fork shows
~3.2 GB (every COLOC worker does real work + GCs, faulting the COW-shared rsID pages), so min≈median≈max
— confirming the gc-COW-breakage mechanism. In `auto` the min/median are tight at ~1.0 GB; the `auto`
max (1800 MB) is a single heavier-working-set fork, which is why the max-vs-max delta (1.67 GB)
understates the parent-footprint removal that the min/median delta (~2.3 GB) captures cleanly.

A secondary effect: in `keep` the serial setup spends minutes reading the 19 rsID tables before forking;
`auto` skips that read, so setup is also faster (incidental — this is a RAM lever, not a wall-clock one).

## Gates

- **Unit (mechanism):** `profiling/coloc-parent-trim-unit.R` — 13/13 PASS in-image (toggle parse,
  read truth-table, lookup-before-rm identity, NULL-rsid safety).
- **Equiv A/B (byte-exact):** `profiling/equiv-check.sh` with `COLOC_TRIM` forwarded; both
  `COLOC_TRIM=auto` and `COLOC_TRIM=keep` `check` runs = `EQUIVALENCE OK` (aggregated summaries +
  7382 `full_results` byte-identical to the pre-change golden) → `auto ≡ keep ≡ main`.
- **Full oracle:** `scripts/validate-advanced.sh` (default `auto`) → **`VALIDATION PASSED`**: "COLOC
  MATCH: 202 colocalized genes reproduced exactly" + "lncRNA MATCH: target-gene set reproduced exactly"
  (4750). No R error signatures.

## Honest perf

This is a **RAM/headroom** lever, not a wall-clock lever: it lets the pipeline fit / avoid OOM on a
low-RAM box, where RAM (not cores) is the binding constraint. The ~2.3 GB/fork reduction is real
physical relief because the keep-mode forks were gc-copying the COW-shared tables private. It does not
speed the COLOC compute itself. Core-count-independent: it removes memory rather than spreading work.
