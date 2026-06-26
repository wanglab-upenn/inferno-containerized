# COLOC compute-loop attribution (profile-first, 2026-06-18)

Branch `coloc-profile-attribution`. Instrument = `profiling/gtex_gwas_colocalization_analysis.instrumented.R`
(regenerated from current production: Variant-A + Tier-1 tabix), `COLOC_PROFILE=1`, full 60-region IBD,
`COLOC_CORES=12` (apples-to-apples with the 2416 s clean-cold baseline). Side-channel timers only
(wrap existing statements → analytical output unchanged). Analyzer `profiling/analyze-profile.R`.

## Headline: the irreducible floor is only 12.6%

836 (chr,tissue) task rows, **85,609 coloc.abf calls**, **17,808 summed worker CPU-s**.
Share of total worker CPU (CPU = user+sys per fork, contention-robust):

| step | CPU s | % | note |
|---|---:|---:|---|
| **gene_name grep (L412/433)** | 5720 | **32.1%** | 66.8 ms/gene × 85,609 — redundant 204,940-row regex, **tissue-invariant** |
| **full_results.txt write** | 5321 | **29.9%** | 62.2 ms/call; wall≈cpu ⇒ **write.table FORMATTING cost, not disk I/O** |
| **SNP match/parse prep** | 3671 | **20.6%** | per-gene `all_eqtl_data[gene_id==..]` + `%in%` on data.frames |
| coloc.abf (CRAN dep) | 2242 | 12.6% | **irreducible floor** — 26.2 ms/call |
| find_genes + subset | 344 | 1.9% | Tier-0 already fast |
| eqtl read (tabix) | 239 | 1.3% | wall 542 (some I/O wait) — Tier-1 did its job |
| summary round-trip (Variant A) | 191 | 1.1% | in-memory, cheap as predicted |
| other (fork/dir.create/cats) | 79 | 0.4% | |

12-core perfect-scaling projection = 17,808/12 ≈ **1484 s**; measured ≈2416 s ⇒ scaling ~61%
efficiency. **Top-10 tasks by CPU are ALL chr6** (MHC, 300–360 genes/tissue, ~175–200 CPU-s each) →
chr6 is the parallel long-pole tail; only 12 of 36 cores in use.

## What this means (reducible vs not)

- **coloc.abf is NOT the bottleneck** (12.6%). The pipeline is dominated by **R-level overhead around it**
  that we own and can change byte-exact. Prior assumption ("compute-bound, only lever is cores") was wrong.
- **Lever 1 — gene_name grep hoist (32%, ~5720 CPU-s):** precompute `gene_id → first gene_name` ONCE
  (COW-shared), replace the per-(gene,tissue) `grep()` with an O(1) lookup. ENSG ids are fixed-width 15-char
  → substring-grep ≡ exact match; `!duplicated(gene_id)` first-row name ≡ `unique(name[grep])[1]`.
  Same playbook as the lncRNA rank-hoist. Highest ROI, lowest risk, byte-exact. Near-total elimination.
- **Lever 2 — SNP match/parse prep (21%, ~3671 CPU-s):** per-gene data.frame re-scan + `%in%`. Split
  `all_eqtl_data` by gene_id ONCE per tag (not re-scan per gene) and hoist the per-tag GWAS `%in%`.
  Byte-exact (same rows), moderate care.
- **Lever 3 — full_results.txt write (30%, ~5321 CPU-s):** CPU is `write.table` double-formatting, not disk.
  Load-bearing output (62 GB, 85,609 files) → must stay byte-identical, so a faster writer (e.g. fwrite)
  needs a byte-identity proof first (different double formatting). Highest payoff, highest risk — phase 2.
- **Cores:** 36 available, 12 used; chr6 is the long pole. Levers 1–2 shrink chr6 tasks directly; raising
  cores closes the 61%→ideal gap. Free, env-only, but deploy-box-dependent.

## Projection
Lever 1 alone: 17,808 → ~12,100 CPU-s → ideal ~1008 s @12c (~30% off COLOC). Levers 1+2: → ~9,500 CPU-s
→ ideal ~790 s; with cores bump toward 30, realistic COLOC ≈ 1.6–2× faster **without touching coloc.abf or
the byte-risky write**. Cracking Lever 3 byte-safely would roughly halve again.

NEXT increment recommendation: **Lever 1 (grep hoist)** as a clean standalone, optionally + Lever 2.
