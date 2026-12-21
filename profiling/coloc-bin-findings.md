# Pre-parsed GTEx data for colocalization (COLOC_READ=bin), 2026-12-20

## Why

After the v1.1.0 speed work, colocalization was 871 s of the 1,298 s IBD example job on a 2-CPU server.
A one-core `Rprof` profile of the IBD colocalization step (`profiling/coloc-standalone.sh` with an
`R_PROFILE_USER` shim, 1,179 s of CPU sampled) showed where the time went:

| Part | CPU s | Share |
|---|---:|---:|
| `read_eqtl_for_task` (tabix + `fread` parsing the text) | 496 | 42% |
| `as.data.frame()` of each tag's eQTL subset (mostly a full `copy()`) | 160 | 14% |
| `abf_region` / `abf_fast` (the colocalization arithmetic) | 138 | 12% |
| everything else (gene lookup, `%in%`, `unique`, `split`, logging, …) | 385 | 32% |

So the largest single cost was turning GTEx text into numbers, again for every job, although the
GTEx data never changes.

## What changed

1. **A pre-parsed copy of each GTEx file** (`*.txt.bin`, next to the `*.txt.tbx.gz`), built once by
   `scripts/build-gtex-coloc-bin.sh`. Per 250 kb block of positions it stores a gzip'd `serialize()` of
   the positions, gene ids and variant ids (as factors) and the p-values fread parsed, in file order,
   followed by a block index and a 24-byte trailer. Only the three columns colocalization reads are kept
   (`gene_id`, `variant_id`, `pval_nominal`); `tss_distance`, `slope` and `slope_se` come back as NA,
   and nothing downstream reads them.
2. **`COLOC_READ=bin`** reads those blocks for the merged ±500 kb windows and keeps the rows with
   `start <= pos <= end`, the rule tabix applies for an index built with `-s1 -b2 -e2`. `auto` now
   prefers the `.txt.bin` when it exists, then tabix, then the whole-file read. The script now refuses
   an unknown `COLOC_READ` value (before, a typo silently meant the whole-file read).
3. **`setDF()` instead of `as.data.frame()`** on each tag's freshly subset eQTL rows: it converts the
   new table in place, and `identical()` to the old result, without the full copy.

## Choices

Block size and compression, measured on the largest file (Thyroid chr1, 16.4 M rows) and the densest
(Thyroid chr6, HLA) with 12 random tags merged into windows, read 3 times:

| Format | chr1 size | chr1 read | chr6 size | chr6 read |
|---|---:|---:|---:|---:|
| tabix + fread (before) | 362 MB | 1.79 s | 294 MB | 5.33 s |
| 1 Mb blocks, gzip | 107 MB | 0.47 s | 84 MB | 1.77 s |
| **250 kb blocks, gzip (chosen)** | **106 MB** | **0.34 s** | **84 MB** | **0.85 s** |
| 250 kb blocks, uncompressed | 366 MB | 0.14 s | 301 MB | 0.38 s |
| 100 kb blocks, gzip | 110 MB | 0.29 s | 86 MB | 0.84 s |

Uncompressed would read about twice as fast again but triples the disk use (the 1,012 tabix files
are ~120 GB; the gzip copies add ~37 GB beside them, the uncompressed ones would need the tabix files
removed). R 3.6.3 in the image has no zstd or lz4. Base R only: no new package.

## Checks

- Every block is read back and compared with what was parsed before the file gets its final name.
- `profiling/coloc-bin-equiv.R`: bin read `identical()` to the tabix read (gene, variant, p-value,
  order, column names and types, empty cases) for whole chromosomes, block edges, single positions,
  regions sharing a block, positions R prints in scientific notation, empty gaps, and random
  pipeline-shaped windows. Thyroid chr22/chr6/chrX: 153 cases, 110.7 M rows; then every chromosome of
  Adrenal_Gland, Artery_Tibial and Brain_Hippocampus: 69 files, 1,449 cases, 693.5 M rows. All identical.
- `profiling/tabix-windows-unit.R`: the mode choice, now with `bin`.
- Full build: 1,012 files, 38.2 GB (tabix: 127.2 GB), 48 min at `PARALLEL=10` on a shared workstation.
- End to end, IBD example, colocalization only (`profiling/coloc-standalone.sh`, 2 CPUs, `COLOC_FULLRESULTS=hits`),
  against `_analysis/reference/advanced/coloc_tables_20261219`:

  | Read | Colocalization step | Whole script | Tables |
  |---|---:|---:|---|
  | `COLOC_READ=tabix` (with the `setDF` change) | 800.7 s | 826 s | 709 byte-identical |
  | `COLOC_READ=bin` | **595.7 s** | 624 s | 709 byte-identical |

  205 s (26%) less. Both ran while a 1000 Genomes build kept the disk busy, so the absolute times are
  high; the gap is the point. The tabix run doubles as the check of the `setDF` change on its own.

## On a 2-CPU server

The IBD example job on an r6a.large (2 CPUs, 16 GB): colocalization 724 s, against 871 s for the same job with
tabix; whole job 19.1 min against 21.6. Every result row equal to the reference.

## What is left

A fresh one-core profile of the `bin` run (521 s of CPU sampled; same shim as above):

| Part | CPU s | Share |
|---|---:|---:|
| colocalization arithmetic (`abf_fast` + `abf_region`) | 194 | 37% |
| `read_eqtl_bin` (of which `memDecompress` 46 s) | 87 | 17% |
| `find_genes_first_run` (`%chin%` over the chromosome's variants, per tag) | 32 | 6% |
| `setDF` of each tag's subset (the `[.data.table` subset itself) | 32 | 6% |
| the Variant-A `write.table` → `read.table` round trip (byte-exactness) | 33 | 6% |
| the per-tag log line (`object.size` 17 s, `format`, `cat`) | 26 | 5% |
| everything else | 117 | 23% |

The step is now spread thin. Cheap leftovers: the log line's `object.size()` (log text only, ~3%);
uncompressed blocks would save most of `memDecompress` (~9%) for 3× the disk.
