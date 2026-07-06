#!/usr/bin/env Rscript
# End-to-end ORFquant ground truth for the chr22 *disagreement* fixture.
#
# Identical chain and shims to dump_orfquant_uorf_ground_truth.R, pointed at the
# chr22_diff_region.* fixture -- the chr22 genes where py-orfquant and ORFquant
# disagreed on the whole-genome SRR15513199 run (start-codon pick, representative
# isoform pick, borderline-pval inclusion/exclusion). Both py-orfquant and this
# chain run on the identical committed fixture, so the disagreements are
# reproduced in isolation and every tier is directly comparable.
#
# Run:
#   conda run -n ribostan Rscript scripts/dump_orfquant_diff_ground_truth.R

suppressMessages({
  library(Biostrings); library(multitaper)
  library(GenomicRanges); library(GenomicFeatures); library(IRanges)
  library(GenomicAlignments); library(Rsamtools); library(txdbmaker)
  library(rtracklayer)
})

ROOT  <- "/fast/home/k/kgresov/py-orfquant"
ORFQ  <- "/fast/home/k/kgresov/ORFquant/R/orfquant.R"
FIX   <- file.path(ROOT, "tests/data/fixtures")
OUT   <- file.path(ROOT, "tests/data/reference")
FASTA <- "/fast/AG_Ohler/Katarina/wf-transcode-ribostan/resources/GRCh38.primary_assembly.genome.subset.fa"
WORK  <- file.path(ROOT, "tests/data/_work_diff"); dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Source ORFquant defs (tolerate the two stray top-level lines).
src <- readLines(ORFQ); tmp <- tempfile(fileext = ".R"); writeLines(src, tmp); source(tmp)

source("/fast/home/k/kgresov/RiboseQC/R/FaFile_Circ.R")
DEFAULT_CIRC_SEQS <- c("chrM","MT","MtDNA","mit","Mito","mitochondrion")

# disjointExons() removed from GenomicFeatures; exonicParts() is the modern equiv.
disjointExons <- function(txdb, aggregateGenes = FALSE, includeTranscripts = TRUE, ...) {
  ep <- GenomicFeatures::exonicParts(txdb, linked.to.single.gene.only = !isTRUE(aggregateGenes))
  if (!"exonic_part" %in% names(mcols(ep))) mcols(ep)$exonic_part <- seq_along(ep)
  mcols(ep) <- mcols(ep)[, c("gene_id", "tx_name", "exonic_part")]
  ep
}

# GenomicFiles::reduceByYield (absent) -- streaming MAP/REDUCE fold.
reduceByYield <- function(X, YIELD, MAP, REDUCE, DONE = function(x) length(x) == 0L, ...) {
  open(X); on.exit(close(X))
  result <- NULL; first <- TRUE
  repeat {
    chunk <- YIELD(X)
    if (DONE(chunk)) break
    mapped <- MAP(chunk)
    if (first) { result <- mapped; first <- FALSE } else result <- REDUCE(result, mapped)
  }
  result
}

GTF   <- file.path(FIX, "chr22_diff_region.gtf")
BAM   <- file.path(FIX, "chr22_diff_region.bam")
RLCUT <- file.path(FIX, "chr22_diff_rl_cutoff.txt")

## 1. annotation -------------------------------------------------------------
cat("== prepare_annotation_files ==\n")
prepare_annotation_files(
  annotation_directory = WORK, gtf_file = GTF, genome_seq = FASTA,
  forge_BSgenome = FALSE, create_TxDb = TRUE, export_bed_tables_TxDb = FALSE,
  annotation_name = "chr22diff", scientific_name = "Homo.sapiens",
  circ_chroms = character(0))
ANNOT <- file.path(WORK, paste0(basename(GTF), "_Rannot"))
stopifnot(file.exists(ANNOT))

## 2. P-site tracks ----------------------------------------------------------
cat("== prepare_for_ORFquant ==\n")
DEST <- file.path(WORK, "chr22_diff_region")
prepare_for_ORFquant(annotation_file = ANNOT, bam_file = BAM,
                     path_to_rl_cutoff_file = RLCUT, dest_name = DEST)
FORQ <- paste0(DEST, "_for_ORFquant")
stopifnot(file.exists(FORQ))

## 3. ORF calls --------------------------------------------------------------
cat("== run_ORFquant ==\n")
PREFIX <- file.path(WORK, "chr22_diff_region")
res <- tryCatch(
  run_ORFquant(for_ORFquant_file = FORQ, annotation_file = ANNOT, n_cores = 1,
               prefix = PREFIX, write_temp_files = FALSE, write_GTF_file = FALSE,
               write_protein_fasta = FALSE, interactive = FALSE),
  error = function(e) { cat("run_ORFquant error:", conditionMessage(e), "\n"); NULL })

RESFILE <- paste0(PREFIX, "_final_ORFquant_results")
if (file.exists(RESFILE)) {
  orfq <- get(load(RESFILE))
  tx <- orfq$ORFs_tx
  getm <- function(col) if (col %in% names(mcols(tx))) {
    v <- mcols(tx)[[col]]
    if (is(v, "List") || is.list(v)) sapply(v, function(z) paste(as.character(z), collapse=",")) else as.character(v)
  } else rep(NA, length(tx))
  odf <- data.frame(
    transcript_id = as.character(seqnames(tx)), start = start(tx), end = end(tx), width = width(tx),
    ORF_id_tr = getm("ORF_id_tr"), gene_id = getm("gene_id"), gene_name = getm("gene_name"),
    pval = as.numeric(getm("pval")), pct_fr = as.numeric(getm("pct_fr")),
    P_sites_raw = as.numeric(getm("P_sites_raw")), P_sites = as.numeric(getm("P_sites")),
    ORF_pct_P_sites = as.numeric(getm("ORF_pct_P_sites")),
    ORFs_pM = as.numeric(getm("ORFs_pM")),
    ORF_category_Tx = getm("ORF_category_Tx"),
    ORF_category_Tx_compatible = getm("ORF_category_Tx_compatible"),
    Protein = getm("Protein"), stringsAsFactors = FALSE)
  odf <- odf[order(odf$transcript_id, odf$start), ]
  write.table(odf, file.path(OUT, "gt_chr22_diff_orfs.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  cat("ORFs called:", nrow(odf), "\n")
  cat("categories:", paste(names(table(odf$ORF_category_Tx)), table(odf$ORF_category_Tx), sep="="), "\n")
} else {
  cat("NO final results file produced\n")
}

unlink(WORK, recursive = TRUE)
cat("DONE\n")
