"""Top-level orchestration.

Reproduces the flow of ORFquant's ``ORFquant`` / ``run_ORFquant`` (``orfquant.R``
3033, 3116): per gene region, select representative transcripts, detect
translated ORFs, collapse genomically-identical ORFs, then classify and quantify.

Two entry points:

- :func:`run_orfquant` — the full pipeline from a genomic BAM (or precomputed
  P-site tracks): P-sites -> region gate -> :func:`select_txs` -> detect ->
  compatible-ORF collapse -> classify -> quantify.
- :func:`detect_and_classify` — takes **transcript-space coverage** directly
  (no BAM), for testing the detection/classification core in isolation.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .annotation import exon_blocks, transcript_sequence
from .classify import classify_orfs
from .detect import detect_translated_orfs_in_tx
from .intervals import tx_interval_to_genome
from .models import Annotation, ORFquantResult
from .psites import GenomeCoverage, PsiteTracks, psites_from_bam
from .quantify import quantify_orfs
from .select import reduce_gene_regions, select_txs
from .sequence import Genome


def detect_and_classify(
    annotation: Annotation,
    coverage_by_tx: dict[str, np.ndarray],
    genome: Genome | None = None,
    start_codons: tuple[str, ...] = ("ATG",),
    pval_cutoff: float = 0.05,
    cutoff_fr_ave: float = 0.5,
) -> ORFquantResult:
    """Detect translated ORFs across transcripts and classify them vs the CDS.

    Parameters
    ----------
    annotation : Annotation
    coverage_by_tx : dict[str, numpy.ndarray]
        transcript_id -> transcript-space P-site coverage vector. Only
        transcripts present here are analysed.
    genome : Genome | None
        Open genome handle; if ``None`` one is opened from
        ``annotation.fasta_path``.
    start_codons : tuple[str, ...]
        Start-codon policy (``("ATG",)`` = ORFquant canonical default).
    pval_cutoff, cutoff_fr_ave : float
        Periodicity thresholds (see :mod:`pyorfquant.detect`).

    Returns
    -------
    ORFquantResult
        ``.orfs`` has one row per detected ORF with ``category_tx`` attached.
    """
    close_genome = False
    if genome is None:
        if annotation.fasta_path is None:
            raise ValueError("no genome: pass `genome` or set annotation.fasta_path")
        genome = Genome(annotation.fasta_path, circular=set(annotation.circular))
        close_genome = True

    code_by_tx = _genetic_code_by_tx(annotation)
    frames = []
    try:
        for tx, cov in coverage_by_tx.items():
            seq = transcript_sequence(annotation, tx, genome)
            if len(cov) != len(seq):
                raise ValueError(
                    f"coverage length {len(cov)} != transcript length {len(seq)} "
                    f"for {tx}"
                )
            det = detect_translated_orfs_in_tx(
                tx, seq, np.asarray(cov, dtype=float),
                table_id=code_by_tx.get(tx, "1"),
                start_codons=start_codons,
                pval_cutoff=pval_cutoff,
                cutoff_fr_ave=cutoff_fr_ave,
            )
            if not det.empty:
                frames.append(det)
    finally:
        if close_genome:
            genome.close()

    orfs = (
        pd.concat(frames, ignore_index=True) if frames else _empty_result_frame()
    )
    if not orfs.empty:
        orfs = classify_orfs(orfs, annotation)
        orfs = _attach_gene_info(orfs, annotation)
    return ORFquantResult(orfs=orfs, genomic={})


def run_orfquant(
    annotation: Annotation,
    bam_path: str | None = None,
    offsets: pd.DataFrame | None = None,
    tracks: PsiteTracks | None = None,
    genome: Genome | None = None,
    start_codons: tuple[str, ...] = ("ATG",),
    pval_cutoff: float = 0.05,
    cutoff_fr_ave: float = 0.5,
    uniq_signal: bool = False,
    min_region_psites: int = 4,
    region: str | None = None,
) -> ORFquantResult:
    """End-to-end ORF detection from a genomic Ribo-seq BAM.

    Mirrors ORFquant's ``run_ORFquant`` (``orfquant.R`` 3116): compute P-site
    tracks, gate gene regions on P-site signal, select representative transcripts
    (:func:`pyorfquant.select.select_txs`), detect translated ORFs, collapse
    genomically-identical ORFs (keeping one representative, recording
    ``compatible_with``), then classify and quantify.

    Parameters
    ----------
    annotation : Annotation
    bam_path : str | None
        Genomic BAM; required unless ``tracks`` is given.
    offsets : pandas.DataFrame | None
        Read-length -> P-site offset table (see :func:`pyorfquant.psites.read_offsets`).
        Required with ``bam_path``.
    tracks : PsiteTracks | None
        Precomputed P-site tracks (skips the BAM step).
    genome : Genome | None
        Open genome; opened from ``annotation.fasta_path`` if omitted.
    start_codons, pval_cutoff, cutoff_fr_ave, uniq_signal
        Detection parameters (ORFquant defaults: ATG only, p<0.05, in-frame>0.5,
        all-reads gating).
    min_region_psites : int
        A region must carry more than this many distinct P-site positions
        (ORFquant's ``>4`` gate).
    region : str | None
        Optional ``"chrom:start-end"`` to restrict the BAM scan.

    Returns
    -------
    ORFquantResult
        ``.orfs`` (one row per ORF, classified + quantified) and ``.genomic``
        (``orf_id`` -> genome-space exon-block DataFrame).
    """
    if tracks is None:
        if bam_path is None or offsets is None:
            raise ValueError("provide either `tracks`, or `bam_path` and `offsets`")
        tracks = psites_from_bam(bam_path, annotation, offsets, region=region)

    cov_all = GenomeCoverage(tracks.all)
    cov_uniq = GenomeCoverage(tracks.unique)
    cov_umm = GenomeCoverage(tracks.unique_mm)

    close_genome = False
    if genome is None:
        if annotation.fasta_path is None:
            raise ValueError("no genome: pass `genome` or set annotation.fasta_path")
        genome = Genome(annotation.fasta_path, circular=set(annotation.circular))
        close_genome = True

    code_by_seq = annotation.genetic_codes
    strand_by_tx = annotation.exons.groupby("transcript_id")["strand"].first()
    seq_by_tx = annotation.exons.groupby("transcript_id")["seqname"].first()

    frames: list[pd.DataFrame] = []
    genomic: dict[str, pd.DataFrame] = {}
    try:
        for reg in reduce_gene_regions(annotation):
            seqname, r_start, r_end, strand = reg
            if cov_all.interval_count(seqname, r_start, r_end, strand) <= min_region_psites:
                continue
            selected = select_txs(annotation, reg, tracks, uniq_signal=uniq_signal)
            if not selected:
                continue
            region_orfs, region_blocks = _detect_region(
                annotation, selected, genome, cov_all, cov_uniq, cov_umm,
                strand_by_tx, seq_by_tx, code_by_seq,
                start_codons, pval_cutoff, cutoff_fr_ave, uniq_signal,
            )
            if region_orfs.empty:
                continue
            region_orfs = _collapse_compatible(region_orfs, region_blocks)
            frames.append(region_orfs)
            for oid in region_orfs["orf_id"]:
                genomic[oid] = region_blocks[oid]
    finally:
        if close_genome:
            genome.close()

    if not frames:
        return ORFquantResult(orfs=_empty_result_frame(), genomic={})
    orfs = pd.concat(frames, ignore_index=True)
    orfs = classify_orfs(orfs, annotation)
    orfs = _attach_gene_info(orfs, annotation)
    orfs = quantify_orfs(orfs)
    return ORFquantResult(orfs=orfs, genomic=genomic)


def _detect_region(
    annotation, selected, genome, cov_all, cov_uniq, cov_umm,
    strand_by_tx, seq_by_tx, code_by_seq,
    start_codons, pval_cutoff, cutoff_fr_ave, uniq_signal,
):
    """Detect ORFs on the selected transcripts of one region.

    Returns ``(orfs_df, blocks_by_orf_id)``. ``blocks_by_orf_id`` maps each
    ORF to its genome-space exon blocks (ascending genomic order), used for the
    compatible-ORF collapse and the genomic output.
    """
    rows = []
    blocks: dict[str, pd.DataFrame] = {}
    for tx in selected:
        strand = strand_by_tx[tx]
        seqname = seq_by_tx[tx]
        eb = exon_blocks(annotation, tx)
        tx_len = sum(e - s + 1 for s, e in eb)
        seq = transcript_sequence(annotation, tx, genome)
        code = code_by_seq.get(seqname, "1")
        c_all = cov_all.coverage(seqname, eb, strand, tx_len)
        c_uniq = cov_uniq.coverage(seqname, eb, strand, tx_len)
        c_umm = cov_umm.coverage(seqname, eb, strand, tx_len)
        det = detect_translated_orfs_in_tx(
            tx, seq, c_all, c_uniq, c_umm,
            table_id=code, start_codons=start_codons,
            pval_cutoff=pval_cutoff, cutoff_fr_ave=cutoff_fr_ave,
            uniq_signal=uniq_signal,
        )
        if det.empty:
            continue
        det["seqname"] = seqname
        det["strand"] = strand
        for r in det.itertuples(index=False):
            gblocks = tx_interval_to_genome(r.start, r.end, eb, strand)
            blocks[r.orf_id] = pd.DataFrame(
                {"seqname": seqname, "start": [b[0] for b in gblocks],
                 "end": [b[1] for b in gblocks], "strand": strand}
            )
        rows.append(det)
    if not rows:
        return _empty_result_frame(), blocks
    return pd.concat(rows, ignore_index=True), blocks


def _collapse_compatible(
    orfs: pd.DataFrame, blocks: dict[str, pd.DataFrame]
) -> pd.DataFrame:
    """Collapse ORFs with identical genome-space block structure to one row.

    ORFquant (``detect_translated_orfs`` lines 545-582) keeps the first ORF of
    each identical-genomic-structure group and records the others in
    ``compatible_with``. Detection order is the transcript-selection order, so
    the kept representative matches ORFquant's.
    """
    seen: dict[tuple, int] = {}
    keep_idx: list[int] = []
    compatible: dict[int, list[str]] = {}
    for pos, r in enumerate(orfs.itertuples(index=False)):
        b = blocks[r.orf_id]
        key = (r.seqname, r.strand, tuple(zip(b["start"], b["end"], strict=True)))
        if key in seen:
            compatible[seen[key]].append(r.orf_id)
        else:
            seen[key] = pos
            keep_idx.append(pos)
            compatible[pos] = []
    out = orfs.iloc[keep_idx].reset_index(drop=True)
    out["compatible_with"] = [
        ";".join(compatible[p]) if compatible[p] else None for p in keep_idx
    ]
    return out


def _genetic_code_by_tx(annotation: Annotation) -> dict[str, str]:
    seqname_by_tx = (
        annotation.exons.groupby("transcript_id")["seqname"].first().to_dict()
    )
    return {
        tx: annotation.genetic_codes.get(sn, "1")
        for tx, sn in seqname_by_tx.items()
    }


def _attach_gene_info(orfs: pd.DataFrame, annotation: Annotation) -> pd.DataFrame:
    return orfs.merge(annotation.tx_gene, on="transcript_id", how="left")


def _empty_result_frame() -> pd.DataFrame:
    return pd.DataFrame(
        columns=["orf_id", "transcript_id", "start", "end", "frame",
                 "start_codon", "protein", "p_sites", "pval", "fstat",
                 "in_frame_fraction", "category_tx"]
    )
