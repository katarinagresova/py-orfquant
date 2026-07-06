"""Command-line entry point.

Mirrors ORFquant's ``run_ORFquant``: given a GTF, genome FASTA, genomic Ribo-seq
BAM and a read-length -> P-site offset table, detect and quantify translated
ORFs and write a results table (+ optional GTF / protein FASTA / BED12).

    py-orfquant --gtf a.gtf --fasta genome.fa --bam ribo.bam \\
                --offsets rl_cutoff.tsv --out orfs.tsv \\
                --gtf-out orfs.gtf --fasta-out orfs.faa --bed-out orfs.bed
"""

from __future__ import annotations

import argparse
import logging
import time

from .annotation import load_annotation
from .io import (
    write_bed12,
    write_detected_gtf,
    write_protein_fasta,
    write_results_table,
)
from .pipeline import run_orfquant
from .psites import read_offsets


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="py-orfquant",
        description="Splice-aware ORF/uORF detection (Python port of ORFquant).",
    )
    parser.add_argument("--gtf", required=True, help="annotation GTF")
    parser.add_argument("--fasta", required=True, help="indexed genome FASTA")
    parser.add_argument("--bam", required=True, help="genomic Ribo-seq BAM (indexed)")
    parser.add_argument("--offsets", required=True,
                        help="read_length/cutoff/compartment offset table (TSV)")
    parser.add_argument("--out", required=True, help="results table (.tsv/.parquet)")
    parser.add_argument("--gtf-out", help="write detected ORFs as GTF")
    parser.add_argument("--fasta-out", help="write ORF proteins as FASTA")
    parser.add_argument("--bed-out", help="write detected ORFs as BED12")
    parser.add_argument("--region", help="restrict to 'chrom' or 'chrom:start-end'")
    parser.add_argument("--cache-dir",
                        help="directory to cache the parsed annotation "
                             "(reused across samples with the same GTF/FASTA)")
    parser.add_argument("--pval", type=float, default=0.05,
                        help="periodicity p-value cutoff (default 0.05)")
    parser.add_argument("--unique-reads", action="store_true",
                        help="gate on unique-read periodicity")
    parser.add_argument("-j", "--jobs", type=int, default=1,
                        help="worker processes for the region scan "
                             "(1=serial, <=0=all CPUs; default 1)")
    parser.add_argument("-v", "--verbose", action="store_true",
                        help="debug-level logging")
    parser.add_argument("-q", "--quiet", action="store_true",
                        help="warnings and errors only")
    args = parser.parse_args(argv)

    level = (
        logging.DEBUG if args.verbose
        else logging.WARNING if args.quiet
        else logging.INFO
    )
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
        datefmt="%H:%M:%S",
    )
    logger = logging.getLogger("pyorfquant.cli")

    t0 = time.perf_counter()
    logger.info("loading annotation: gtf=%s fasta=%s", args.gtf, args.fasta)
    annotation = load_annotation(args.gtf, args.fasta, cache_dir=args.cache_dir)
    offsets = read_offsets(args.offsets)
    result = run_orfquant(
        annotation, bam_path=args.bam, offsets=offsets,
        pval_cutoff=args.pval, uniq_signal=args.unique_reads, region=args.region,
        n_jobs=args.jobs,
    )
    logger.info("writing results table -> %s", args.out)
    write_results_table(result, args.out)
    if args.gtf_out:
        write_detected_gtf(result, args.gtf_out)
    if args.fasta_out:
        write_protein_fasta(result, args.fasta_out)
    if args.bed_out:
        write_bed12(result, args.bed_out)
    logger.info("done: %d ORFs in %.1fs -> %s",
                len(result.orfs), time.perf_counter() - t0, args.out)
    print(f"py-orfquant: {len(result.orfs)} ORFs -> {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
