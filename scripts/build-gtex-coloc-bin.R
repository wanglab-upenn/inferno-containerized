## scripts/build-gtex-coloc-bin.R <in .txt.tbx.gz> <out .txt.bin> — write the pre-parsed copy of one GTEx file
## that COLOC_READ=bin reads (format: read_eqtl_bin in gtex_gwas_colocalization_analysis.R).
## Run inside inferno-advanced:dev (scripts/build-gtex-coloc-bin.sh does), so the p-values are parsed by the
## same R and data.table build as the pipeline's tabix read. Keeps gene_id, variant_id and pval_nominal only.
suppressMessages(library(data.table)); setDTthreads(1)
a <- commandArgs(TRUE); if(length(a) != 2L) stop("usage: build-gtex-coloc-bin.R <in.txt.tbx.gz> <out.txt.bin>")
src <- a[1]; out <- a[2]
BLOCK <- 250000L; MAGIC <- "GTXCBIN1"

## the re-encode's columns: bare chr, pos, then the 6 GTEx columns; parse pval exactly as the tabix read does
d <- fread(cmd=paste("zcat", shQuote(src)), header=FALSE, sep="\t", select=c(1, 2, 3, 4, 6),
           colClasses=list(character=1:4, numeric=6))
if(nrow(d) == 0L) stop("no rows in ", src)
chr <- unique(d$V1); if(length(chr) != 1L) stop("expected one chromosome in ", src, ", found ", length(chr))
pos <- as.integer(d$V2)
if(anyNA(pos) || any(pos < 1L)) stop("a position in ", src, " is not a positive integer")
if(is.unsorted(pos)) stop(src, " is not sorted by position")
if(anyNA(d$V3) || anyNA(d$V4)) stop("a gene or variant id in ", src, " reads as NA")

runs <- rle(pos %/% BLOCK)$lengths; ends <- cumsum(runs); starts <- ends - runs + 1L
nb <- length(runs); first <- last <- integer(nb); off <- len <- numeric(nb); at <- 0
blocks <- vector("list", nb)
tmp <- paste0(out, ".part"); con <- file(tmp, "wb")
for(k in seq_len(nb)) {
    i <- starts[k]:ends[k]; g <- d$V3[i]; v <- d$V4[i]
    raw <- memCompress(serialize(list(pos=pos[i], gene=factor(g, levels=unique(g)),
                                      variant=factor(v, levels=unique(v)), pval=d$V6[i]), NULL, xdr=FALSE), "gzip")
    writeBin(raw, con)
    first[k] <- pos[i[1L]]; last[k] <- pos[i[length(i)]]; off[k] <- at; len[k] <- length(raw); at <- at + length(raw)
}
idx <- list(format=1L, chr=chr, block=BLOCK, source=basename(src), rows=nrow(d),
            first=first, last=last, off=off, len=len)
raw <- memCompress(serialize(idx, NULL, xdr=FALSE), "gzip")
writeBin(raw, con); writeBin(charToRaw(MAGIC), con); writeBin(c(at, length(raw)), con, size=8L, endian="little")
close(con)

## read every block back and compare with what was parsed, before the file takes its final name
con <- file(tmp, "rb")
invisible(seek(con, -24, origin="end")); stopifnot(rawToChar(readBin(con, "raw", 8L)) == MAGIC)
w <- readBin(con, "double", 2L, size=8L, endian="little"); invisible(seek(con, w[1]))
back <- unserialize(memDecompress(readBin(con, "raw", w[2]), "gzip")); stopifnot(identical(back, idx))
for(k in seq_len(nb)) {
    i <- starts[k]:ends[k]; invisible(seek(con, off[k]))
    b <- unserialize(memDecompress(readBin(con, "raw", len[k]), "gzip"))
    if(!identical(b$pos, pos[i]) || !identical(as.character(b$gene), d$V3[i]) ||
       !identical(as.character(b$variant), d$V4[i]) || !identical(b$pval, d$V6[i]))
        stop("block ", k, " of ", tmp, " does not read back as written")
}
close(con)
if(!file.rename(tmp, out)) stop("could not rename ", tmp)
cat(sprintf("%s: %d rows, %d blocks, %.1f MB (source %.1f MB)\n", basename(out), nrow(d), nb,
            file.size(out) / 1e6, file.size(src) / 1e6))
