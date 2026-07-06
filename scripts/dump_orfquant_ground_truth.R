#!/usr/bin/env Rscript
# End-to-end ORFquant ground truth for py-orfquant Tier-C/D tests.
#
# Runs the real ORFquant chain on the committed chr22 fixtures:
#   prepare_annotation_files -> prepare_for_ORFquant -> run_ORFquant
# and dumps annotation tables, P-site tracks and final ORF calls as TSVs that
# the Python tests must reproduce. ORFquant cannot be *installed* here, but its
# functions source cleanly against the light Bioconductor packages present in
# the `ribostan` conda env (the FaFile_Circ helper from RiboseQC is shimmed).
#
# Run:
#   conda run -n ribostan Rscript scripts/dump_orfquant_ground_truth.R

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
WORK  <- file.path(ROOT, "tests/data/_work"); dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# Source ORFquant defs (tolerate the two stray top-level lines).
src <- readLines(ORFQ); tmp <- tempfile(fileext = ".R"); writeLines(src, tmp); source(tmp)

# Use the genuine FaFile_Circ class from the RiboseQC clone (the S4/RefClass
# ORFquant expects), rather than a shim.
source("/fast/home/k/kgresov/RiboseQC/R/FaFile_Circ.R")
DEFAULT_CIRC_SEQS <- c("chrM","MT","MtDNA","mit","Mito","mitochondrion")

# disjointExons() was removed from GenomicFeatures; exonicParts() is the modern
# equivalent. aggregateGenes=TRUE (keep multi-gene parts) <-> single.gene.only=FALSE.
disjointExons <- function(txdb, aggregateGenes = FALSE, includeTranscripts = TRUE, ...) {
  ep <- GenomicFeatures::exonicParts(txdb, linked.to.single.gene.only = !isTRUE(aggregateGenes))
  # exonicParts omits exonic_part when aggregating genes; ORFquant only deletes
  # that column, so a synthetic index is fine. Keep the 3 legacy columns.
  if (!"exonic_part" %in% names(mcols(ep))) mcols(ep)$exonic_part <- seq_along(ep)
  mcols(ep) <- mcols(ep)[, c("gene_id", "tx_name", "exonic_part")]
  ep
}

# GenomicFiles::reduceByYield (absent) chunks a BamFile through MAP then folds
# chunks with REDUCE. Standard streaming semantics; identical result to the
# package for any number of chunks.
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

GTF   <- file.path(FIX, "chr22_region.gtf")
BAM   <- file.path(FIX, "chr22_region.bam")
RLCUT <- file.path(FIX, "rl_cutoff.txt")

## 1. annotation -------------------------------------------------------------
cat("== prepare_annotation_files ==\n")
prepare_annotation_files(
  annotation_directory = WORK, gtf_file = GTF, genome_seq = FASTA,
  forge_BSgenome = FALSE, create_TxDb = TRUE, export_bed_tables_TxDb = FALSE,
  annotation_name = "chr22test", scientific_name = "Homo.sapiens",
  circ_chroms = character(0))
ANNOT <- file.path(WORK, paste0(basename(GTF), "_Rannot"))
stopifnot(file.exists(ANNOT))

load_annotation(ANNOT)  # -> GTF_annotation, genome_seq

# cds_txs_coords: transcript-space CDS (1-based; GENCODE => stop excluded)
cc <- GTF_annotation$cds_txs_coords
cc_df <- data.frame(
  transcript_id = as.character(seqnames(cc)),
  start = start(cc), end = end(cc), width = width(cc),
  gene_id = if ("gene_id" %in% names(mcols(cc))) as.character(mcols(cc)$gene_id) else NA,
  stringsAsFactors = FALSE)
write.table(cc_df, file.path(OUT, "gt_cds_txs_coords.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("cds_txs_coords rows:", nrow(cc_df), "\n")

# start/stop codons (genomic, single-nt, strand-aware). type/transcript_id are Lists.
ss <- GTF_annotation$start_stop_codons
ss_df <- data.frame(
  seqname = as.character(seqnames(ss)), pos = start(ss), strand = as.character(strand(ss)),
  type = sapply(mcols(ss)$type, function(z) paste(sort(unique(z)), collapse = ",")),
  transcript_id = sapply(mcols(ss)$transcript_id, function(z) paste(sort(unique(z)), collapse = ",")),
  stringsAsFactors = FALSE)
write.table(ss_df, file.path(OUT, "gt_start_stop_codons.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("start_stop_codons rows:", nrow(ss_df), "\n")

writeLines(as.character(GTF_annotation$stop_in_gtf), file.path(OUT, "gt_stop_in_gtf.txt"))

## 2. P-site tracks ----------------------------------------------------------
cat("== prepare_for_ORFquant ==\n")
DEST <- file.path(WORK, "chr22_region")
prepare_for_ORFquant(annotation_file = ANNOT, bam_file = BAM,
                     path_to_rl_cutoff_file = RLCUT, dest_name = DEST)
FORQ <- paste0(DEST, "_for_ORFquant")
stopifnot(file.exists(FORQ))
forq <- get(load(FORQ))

# per-position expansion of a run-length P-site GRanges -> (seqname,pos,strand,score)
expand_ps <- function(gr) {
  if (length(gr) == 0) return(data.frame(seqname=character(), pos=integer(), strand=character(), score=numeric()))
  do.call(rbind, lapply(seq_along(gr), function(i) {
    data.frame(seqname = as.character(seqnames(gr)[i]),
               pos = start(gr)[i]:end(gr)[i], strand = as.character(strand(gr)[i]),
               score = rep(mcols(gr)$score[i], width(gr)[i]), stringsAsFactors = FALSE)
  }))
}
for (nm in c("P_sites_all","P_sites_uniq","P_sites_uniq_mm")) {
  d <- expand_ps(forq[[nm]])
  d <- d[order(d$strand, d$pos), ]
  write.table(d, file.path(OUT, paste0("gt_", nm, ".tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
  cat(nm, "positions:", nrow(d), " total score:", sum(d$score), "\n")
}
if (!is.null(forq$junctions) && length(forq$junctions) > 0) {
  j <- forq$junctions
  jdf <- data.frame(seqname = as.character(seqnames(j)), start = start(j), end = end(j),
                    strand = as.character(strand(j)),
                    reads = if ("reads" %in% names(mcols(j))) mcols(j)$reads else NA,
                    unique_reads = if ("unique_reads" %in% names(mcols(j))) mcols(j)$unique_reads else NA,
                    stringsAsFactors = FALSE)
  write.table(jdf, file.path(OUT, "gt_junctions.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  cat("junctions:", nrow(jdf), "\n")
}

## 3. ORF calls --------------------------------------------------------------
cat("== run_ORFquant ==\n")
PREFIX <- file.path(WORK, "chr22_region")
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
  write.table(odf, file.path(OUT, "gt_orfs.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  cat("ORFs called:", nrow(odf), "\n")
  cat("categories:", paste(names(table(odf$ORF_category_Tx)), table(odf$ORF_category_Tx), sep="="), "\n")
} else {
  cat("NO final results file produced\n")
}

# tidy up regenerable intermediates (annotation Rannot/TxDb, for_ORFquant, results)
unlink(WORK, recursive = TRUE)
cat("DONE\n")
