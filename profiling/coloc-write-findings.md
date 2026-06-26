# COLOC full_results.txt write — Lever 3 feasibility (2026-06-18)

Branch `coloc-fullresults-fwrite`. Question: can a faster writer reproduce `write.table`'s EXACT bytes
for the per-gene `*_full_results.txt` files (29.9% of COLOC worker CPU; see
`profiling/coloc-overhead-findings.md`)? Probes: `profiling/coloc-write-probe{,-broad,-diff}.R`.

## What's written
`write.table(this_pval_coloc_results[['results']], file=…, quote=F, sep="\t", col.names=T, row.names=F)`
per (gene,tissue) — **85,609 files, 62 GB, median 518 KB** (max 5 MB). 16 cols: `snp` (char) + 14
high-precision numeric (`pvalues/MAF/V/z/r/lABF .df1/.df2`, `internal.sum.lABF`, `SNP.PP.H4`) + `rsID`
(char). The cost is `write.table`'s R-level formatting of the doubles at full (~15 sig-fig) precision —
it is **CPU (formatting), not disk** (wall≈cpu in the profile). No `options(digits/scipen)` is set.

## ⛔ REJECTED (2026-06-19): fwrite is NOT byte-identical on RAW doubles — the feasibility probe was confounded

**Lever 3 was abandoned at the 4-region gate.** The extended `equiv-check.sh` (Task 2, which byte-diffs
the real `full_results`) found **all 7382 files differ** between the `write.table` golden and the `fwrite`
candidate. Root cause: **`write.table` renders doubles at fixed ~15 significant figures (column-wise
`format()`); `fwrite` renders the shortest round-tripping decimal (15–17 sig figs, different last digit).**
They disagree on the *last* significant digit of most high-precision values
(`write.table 1.82919100153841` vs `fwrite 1.82919100153842`), so every multi-thousand-row file hits ≥1.

**Why the feasibility probe (below) was WRONG:** it tested `write.table(D)` vs `fwrite(D)` where
`D = read.table(golden_file)` — but `read.table` snaps each value to the 15-sig-fig grid `write.table`
already wrote, and on that grid the two writers happen to agree. The **raw** coloc.abf doubles are not on
that grid. `profiling/coloc-write-probe-raw.R` reproduces the truth on raw random coloc-like doubles:
`fwrite(D)` 7.6× but byte≠write.table; and **no byte-identical formatter is fast** —
`as.character` 1.0×, `sprintf %.15g` 1.7×, `formatC g15` 1.9×, `format(digits=15)` 1.1× — **and none of
them reproduce `write.table`'s exact bytes** (write.table's per-column `format()` digit-selection differs
from all of them). The matching path (`format`) is `write.table`'s own bottleneck, so it gives no speedup.

**Conclusion:** under the byte-exact constraint, there is no faster writer for `write.table`'s 15-sig-fig
output. The 7.4× was an illusion of `fwrite`'s different (lossless-vs-lossy) formatting. **Do not retry
fwrite/sprintf/formatC for full_results** unless the project ever accepts a one-time precision change to
the `full_results` deliverable (it currently does not — byte-exact reproducibility is the contract).
Salvaged: the `equiv-check.sh` `full_results` byte-diff + `fullresults-corpus-diff.sh` are genuine gate
improvements (they caught this). Remaining COLOC lever = the cores bump. See [[coloc-performance]].

---

## (superseded) Original feasibility — fwrite looked byte-identical AND 7.4× faster — the CONFOUNDED probe

- **Single-file speed probe** (`coloc-write-probe.R`, real 3,253-row file): `write.table` 7.4 ms/file;
  **`fwrite(df, sep="\t", quote=FALSE)` = 1.0 ms/file (7.4×) and byte-identical to `write.table`.**
  (`format(digits=15)+fwrite` and `formatC+fwrite` both DIFFER — different notation/padding — and aren't
  faster; not needed.)
- **Confound found + corrected.** A first broad sweep compared `fwrite(read.table(f))` to the original
  `f` and saw 114/201 differ — but that is **`read.table` re-rounding** some doubles (the same
  write→read re-round Variant A documented), NOT a writer difference. Production writes the in-memory
  `D_raw` ONCE and never round-trips through `read.table`, so the correct test is
  **`write.table(D)` vs `fwrite(D)` on the same in-memory `D`**.
- **Corrected broad sweep** (`coloc-write-probe-broad.R`, 400 size-stratified real files):
  **400/400 byte-identical `write.table(D)==fwrite(D)`, ~38.6 M values, 0 differences.** Both writers
  emit the shortest round-tripping decimal and agree across the production value distribution.

## Why it works / residual risk
`write.table` (no digits set) and `fwrite` both render the shortest decimal that round-trips the double,
and they agree on this data's magnitudes incl. scientific-notation cases (e.g. `5.87854550144076e-16`).
This is an **empirical** agreement, not by construction (different float→string code paths), so the
increment must be gated by a **real `full_results` byte-diff**, not just the probe.

## Design implication (Lever 3)
- Production: swap the one `write.table(...)` at the per-gene `*_full_results.txt` write for
  `data.table::fwrite(..., sep="\t", quote=FALSE)`. `data.table` is already in `inferno-advanced:dev`
  (zero new dep). No production toggle (byte gate is the net), matching Levers 1+2.
- Gates: (1) formalized unit probe `write.table(D)==fwrite(D)` on real + edge-case data; (2) **EXTEND**
  `equiv-check.sh` to byte-diff the per-gene `full_results.txt` over the 4 regions (it currently diffs
  only the aggregated summaries — `full_results` is what changes here); (3) full-corpus `full_results`
  byte-diff golden(write.table) vs candidate(fwrite) over all 85,609 files + the 202/4750 oracle.
- Projection: write 5,321 → ~720 CPU-s; post-Levers-1+2 `full_results` is now the largest COLOC CPU
  component (~60% of what remains), so this is the dominant remaining lever — COLOC could roughly halve
  again (measure on the gate run). Remaining after: the cores bump.
