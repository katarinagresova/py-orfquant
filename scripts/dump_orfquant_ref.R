#!/usr/bin/env Rscript
# Dump ORFquant reference outputs for py-orfquant ground-truth tests.
#
# ORFquant cannot be fully installed here (devtools/Gviz/tidyverse chain fails on
# missing system libs), but its functions are self-contained and can be sourced
# with only the light packages that ARE installed. We source orfquant.R and call
# the individual functions on fixed inputs, writing references to
# tests/data/reference/. Python must reproduce these.
#
# Run inside the `ribostan` conda env:
#   conda run -n ribostan Rscript scripts/dump_orfquant_ref.R

suppressMessages({
  library(Biostrings); library(multitaper)
  library(GenomicRanges); library(GenomicFeatures); library(IRanges)
})

ORFQ <- "/fast/home/k/kgresov/ORFquant/R/orfquant.R"
OUT  <- "/fast/home/k/kgresov/py-orfquant/tests/data/reference"
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# Source ORFquant function definitions (tolerate the two stray top-level lines).
src <- readLines(ORFQ)
tmp <- tempfile(fileext = ".R"); writeLines(src, tmp)
source(tmp)

## ---------------------------------------------------------------------------
## 1. get_orfs  -> ref_get_orfs.tsv
## ---------------------------------------------------------------------------
gc <- getGeneticCode("1")
seqs <- list(
  # ATG AAA CCC GGG TAA  -> ORF 4-15 (stop excluded)
  simple      = "GGGATGAAACCCGGGTAACCC",
  # nested starts sharing a stop: ATG ... ATG ... TAA
  nested      = "ATGCCCATGAAATAAGGG",
  # ORF on frame 1
  frame1      = "GATGAAACCCTAAG",
  # two separate ORFs in frame 0
  two_orfs    = "ATGAAATAAATGCCCGGGTAA",
  # no stop downstream -> no ORF
  no_stop     = "ATGAAACCCGGGAAA",
  # longer ORF
  longer      = paste0("ATG", paste(rep("GCT", 20), collapse = ""), "TAA")
)
rows <- list()
for (nm in names(seqs)) {
  orfs <- get_orfs(nm, DNAString(seqs[[nm]]), get_all_starts = TRUE,
                   genetic_code_table = gc)
  for (fr in names(orfs)) {
    gr <- orfs[[fr]]
    if (length(gr) == 0) next
    frame_u <- as.integer(sub("frame_", "", fr))
    for (i in seq_along(gr)) {
      rows[[length(rows) + 1]] <- data.frame(
        seq_name = nm, frame = frame_u,
        start = start(gr)[i], end = end(gr)[i],
        stringsAsFactors = FALSE)
    }
  }
}
get_orfs_df <- do.call(rbind, rows)
write.table(get_orfs_df, file.path(OUT, "ref_get_orfs.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("wrote ref_get_orfs.tsv (", nrow(get_orfs_df), " rows)\n", sep = "")
# also dump the sequences so Python uses identical inputs
write.table(data.frame(seq_name = names(seqs), sequence = unlist(seqs)),
            file.path(OUT, "ref_get_orfs_seqs.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

## ---------------------------------------------------------------------------
## 2. take_Fvals_spect  -> ref_ftest.tsv  (+ coverage vectors)
## ---------------------------------------------------------------------------
set.seed(42)
mk_periodic <- function(n, amp, noise) {
  base <- rep(c(amp, 0, 0), length.out = n)
  pmax(0, round(base + rnorm(n, 0, noise)))
}
covs <- list(
  periodic_30   = mk_periodic(30, 5, 0.3),
  periodic_90   = mk_periodic(90, 4, 0.5),
  periodic_300  = mk_periodic(300, 3, 0.6),
  flat_60       = rep(2, 60),
  short_15      = mk_periodic(15, 6, 0.2),
  random_120    = pmax(0, round(rnorm(120, 2, 1)))
)
ft_rows <- list()
for (nm in names(covs)) {
  x <- as.numeric(covs[[nm]])
  taper_n <- if (length(x) < 25) 50 else length(x)
  sl <- dpss(n = taper_n, k = 24, nw = 12)
  v  <- take_Fvals_spect(x = x, n_tapers = 24, time_bw = 12, slepians_values = sl)
  pval <- pf(q = v[1], df1 = 2, df2 = (2 * 24) - 2, lower.tail = FALSE)
  ft_rows[[nm]] <- data.frame(cov_name = nm, n = length(x),
                              fstat = v[1], spec = v[2], pval = pval,
                              stringsAsFactors = FALSE)
}
ftest_df <- do.call(rbind, ft_rows)
write.table(ftest_df, file.path(OUT, "ref_ftest.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
# dump the coverage vectors (space-separated) so Python uses identical inputs
covlines <- vapply(names(covs), function(nm)
  paste0(nm, "\t", paste(covs[[nm]], collapse = ",")), character(1))
writeLines(covlines, file.path(OUT, "ref_ftest_covs.tsv"))
cat("wrote ref_ftest.tsv (", nrow(ftest_df), " rows)\n", sep = "")

## ---------------------------------------------------------------------------
## 3. classification tree  -> ref_classify_tx.tsv
##    Verbatim copy of the annotate_ORFs transcript-space cascade
##    (orfquant.R lines 2782-2800; last-true-wins). Inputs are the already-
##    stop-exclusive detected (sta,sto) and annotated (ann_sta,ann_sto) values.
## ---------------------------------------------------------------------------
classify_tx_R <- function(sta, sto, ann_sta, ann_sto) {
  cat_ <- NA_character_
  if (sto == ann_sto) {
    if (sta == ann_sta) cat_ <- "ORF_annotated"
    if (sta <  ann_sta) cat_ <- "N_extension"
    if (sta >  ann_sta) cat_ <- "N_truncation"
  } else {
    if (sta <  ann_sta & sto <  ann_sto) cat_ <- "overl_uORF"
    if (sta <  ann_sta & sto <  ann_sta) cat_ <- "uORF"
    if (sta <  ann_sta & sto >  ann_sto) cat_ <- "NC_extension"
    if (sta >  ann_sta & sto >  ann_sto) cat_ <- "overl_dORF"
    if (sta >  ann_sto & sto >  ann_sto) cat_ <- "dORF"
    if (sta >  ann_sta & sto <  ann_sto) cat_ <- "nested_ORF"
    if (sta == ann_sta & sto <  ann_sto) cat_ <- "C_truncation"
    if (sta == ann_sta & sto >  ann_sto) cat_ <- "C_extension"
  }
  cat_
}
ann_sta <- 100L; ann_sto <- 400L  # annotated CDS, stop-exclusive tx coords
# vary detected ORF start/stop across values that exercise every branch
stas <- c(40, 70, 100, 130, 250, 400, 430, 460)
stos <- c(70, 99, 100, 250, 399, 400, 430, 460)
grid <- expand.grid(sta = stas, sto = stos)
grid <- grid[grid$sta <= grid$sto, ]  # start <= stop
grid$ann_sta <- ann_sta; grid$ann_sto <- ann_sto
grid$category <- mapply(classify_tx_R, grid$sta, grid$sto, grid$ann_sta, grid$ann_sto)
write.table(grid, file.path(OUT, "ref_classify_tx.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
cat("wrote ref_classify_tx.tsv (", nrow(grid), " rows)\n", sep = "")

cat("DONE\n")
