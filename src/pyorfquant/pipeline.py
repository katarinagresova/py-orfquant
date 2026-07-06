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

import logging
import multiprocessing as mp
import os
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

from .annotation import exon_blocks, transcript_sequence
from .classify import classify_orfs
from .detect import detect_translated_orfs_in_tx
from .intervals import tx_interval_to_genome
from .models import Annotation, ORFquantResult
from .psites import GenomeCoverage, PsiteTracks, psites_from_bam
from .quantify import orfs_pm, select_quantify_orfs
from .select import reduce_gene_regions, select_txs
from .sequence import Genome

logger = logging.getLogger(__name__)


def _log_region_progress(i, total, n_signal, n_orfs, t_start):
    """Emit a one-line region-loop progress update with rate + ETA."""
    elapsed = time.perf_counter() - t_start
    rate = i / elapsed if elapsed > 0 else 0.0
    eta = (total - i) / rate if rate > 0 else float("nan")
    logger.info(
        "run_orfquant:   %d/%d regions (%.0f%%) | %d with signal | %d ORFs | "
        "%.0f reg/s | ETA %.0fs",
        i, total, 100.0 * i / total, n_signal, n_orfs, rate, eta,
    )


# Per-region work is independent across gene regions, so it parallelises cleanly
# (ORFquant's ``n_cores``; OPEN_ISSUES B8). Workers are forked, inheriting the
# large read-only context (annotation, coverage indexes, P-site tracks) via
# copy-on-write; only the small per-region result is pickled back. Each worker
# opens its OWN genome handle — a forked pysam FASTA file descriptor is unsafe to
# share. ``ProcessPoolExecutor.map`` preserves region order, so the assembled ORF
# set is identical to the serial path.
_WORKER_CTX: dict = {}


def _resolve_jobs(n_jobs: int | None) -> int:
    if n_jobs is None or n_jobs <= 0:
        return os.cpu_count() or 1
    return int(n_jobs)


def _worker_init() -> None:
    """Open a per-worker genome handle (runs once in each forked worker)."""
    ann = _WORKER_CTX["annotation"]
    _WORKER_CTX["genome"] = Genome(ann.fasta_path, circular=set(ann.circular))


def _process_region(reg):
    """Full per-region pipeline: gate -> select_txs -> detect -> collapse -> quantify.

    Returns ``(selected, region_orfs_or_None, blocks_or_None)`` where ``selected``
    is whether the region passed the gate and had selectable transcripts (for the
    ``n_signal`` counter). ORFquant runs ``select_quantify_ORFs`` here, per region,
    which BOTH prunes ORFs (ORF-level parsimony + iterative per-ORF-% cutoff) and
    assigns their deconvolved ``P_sites`` -- so the returned ORFs are already the
    final surviving set with ``p_sites_norm`` / ``orf_pct_p_sites`` attached. Reads
    shared state from :data:`_WORKER_CTX`.
    """
    c = _WORKER_CTX
    cov_all = c["cov_all"]
    seqname, r_start, r_end, strand = reg
    if cov_all.interval_count(seqname, r_start, r_end, strand) <= c["min_region_psites"]:
        return (False, None, None)
    selected = select_txs(c["annotation"], reg, c["tracks"], uniq_signal=c["uniq_signal"])
    if not selected:
        return (False, None, None)
    region_orfs, region_blocks = _detect_region(
        c["annotation"], selected, c["genome"], cov_all, c["cov_uniq"], c["cov_umm"],
        c["strand_by_tx"], c["seq_by_tx"], c["code_by_seq"],
        c["start_codons"], c["pval_cutoff"], c["cutoff_fr_ave"], c["uniq_signal"],
    )
    if region_orfs.empty:
        return (True, None, None)
    collapsed = _collapse_compatible(region_orfs, region_blocks)
    collapsed = _attach_gene_info(collapsed, c["annotation"])
    quantified, kept_blocks = select_quantify_orfs(
        collapsed, region_blocks, cov_all, c["cov_uniq"], c["tracks"].junctions,
        uniq_signal=c["uniq_signal"],
    )
    if quantified.empty:
        return (True, None, None)
    return (True, quantified, kept_blocks)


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
    n_jobs: int = 1,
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
    n_jobs : int
        Worker processes for the region loop (the dominant cost). ``1`` = serial
        (default); ``<=0`` = all CPUs. Regions are independent and results are
        assembled in region order, so the output is identical regardless of
        ``n_jobs``.

    Returns
    -------
    ORFquantResult
        ``.orfs`` (one row per ORF, classified + quantified) and ``.genomic``
        (``orf_id`` -> genome-space exon-block DataFrame).
    """
    if tracks is None:
        if bam_path is None or offsets is None:
            raise ValueError("provide either `tracks`, or `bam_path` and `offsets`")
        t_ps = time.perf_counter()
        logger.info("run_orfquant: computing P-site tracks from %s%s",
                    bam_path, f" (region {region})" if region else "")
        tracks = psites_from_bam(bam_path, annotation, offsets, region=region)
        logger.info("run_orfquant: P-site tracks ready in %.1fs "
                    "(%d all / %d unique positions)",
                    time.perf_counter() - t_ps, len(tracks.all), len(tracks.unique))

    cov_all = GenomeCoverage(tracks.all)
    cov_uniq = GenomeCoverage(tracks.unique)
    cov_umm = GenomeCoverage(tracks.unique_mm)

    if genome is None and annotation.fasta_path is None:
        raise ValueError("no genome: pass `genome` or set annotation.fasta_path")

    code_by_seq = annotation.genetic_codes
    # Precomputed in load_annotation (avoids a full-table groupby over ~3M rows).
    strand_by_tx = annotation.strand_by_tx
    seq_by_tx = annotation.seqname_by_tx

    regions = reduce_gene_regions(annotation)
    n_regions = len(regions)
    log_every = max(1, n_regions // 100)

    n_jobs = _resolve_jobs(n_jobs)
    if n_jobs > 1 and annotation.fasta_path is None:
        logger.warning("run_orfquant: no annotation.fasta_path; forcing serial")
        n_jobs = 1

    # Read-only context for the per-region worker. Serial uses it in-process;
    # parallel workers inherit it by fork (copy-on-write) and each open their own
    # genome handle (see _worker_init).
    _WORKER_CTX.clear()
    _WORKER_CTX.update(
        annotation=annotation, tracks=tracks,
        cov_all=cov_all, cov_uniq=cov_uniq, cov_umm=cov_umm,
        strand_by_tx=strand_by_tx, seq_by_tx=seq_by_tx, code_by_seq=code_by_seq,
        start_codons=start_codons, pval_cutoff=pval_cutoff,
        cutoff_fr_ave=cutoff_fr_ave, uniq_signal=uniq_signal,
        min_region_psites=min_region_psites,
    )

    logger.info("run_orfquant: scanning %d gene regions for translated ORFs "
                "(%d worker%s)", n_regions, n_jobs, "" if n_jobs == 1 else "s")
    t_loop = time.perf_counter()
    n_signal = 0
    frames: list[pd.DataFrame] = []
    genomic: dict[str, pd.DataFrame] = {}

    def _consume(i, res):
        nonlocal n_signal
        sel, region_orfs, region_blocks = res
        if sel:
            n_signal += 1
        if region_orfs is not None:
            frames.append(region_orfs)
            for oid in region_orfs["orf_id"]:
                genomic[oid] = region_blocks[oid]
        if i % log_every == 0 or i == n_regions:
            _log_region_progress(i, n_regions, n_signal, len(genomic), t_loop)

    try:
        if n_jobs == 1:
            close_genome = genome is None
            _WORKER_CTX["genome"] = genome or Genome(
                annotation.fasta_path, circular=set(annotation.circular))
            try:
                for i, reg in enumerate(regions, 1):
                    _consume(i, _process_region(reg))
            finally:
                if close_genome:
                    _WORKER_CTX["genome"].close()
        else:
            chunksize = max(1, n_regions // (n_jobs * 20))
            with ProcessPoolExecutor(
                max_workers=n_jobs, mp_context=mp.get_context("fork"),
                initializer=_worker_init,
            ) as ex:
                for i, res in enumerate(
                    ex.map(_process_region, regions, chunksize=chunksize), 1
                ):
                    _consume(i, res)
    finally:
        _WORKER_CTX.clear()

    logger.info("run_orfquant: region scan done in %.1fs — %d/%d regions had "
                "translation signal, %d ORFs detected",
                time.perf_counter() - t_loop, n_signal, n_regions, len(genomic))

    if not frames:
        return ORFquantResult(orfs=_empty_result_frame(), genomic={})
    orfs = pd.concat(frames, ignore_index=True)
    logger.info("run_orfquant: classifying %d ORFs", len(orfs))
    # P_sites (p_sites_norm) and per-gene ORF_pct_P_sites are assigned per region
    # in select_quantify_orfs; ORFs_pM is a transcriptome-wide TPM over the final
    # assigned P_sites, so it is computed once here (ORFquant orfquant.R 3244-3246).
    orfs = classify_orfs(orfs, annotation)
    orfs = _finalize_orfs_pm(orfs)
    return ORFquantResult(orfs=orfs, genomic=genomic)


def _finalize_orfs_pm(orfs: pd.DataFrame) -> pd.DataFrame:
    """Transcriptome-wide ``ORFs_pM`` from the assigned ``p_sites_norm``.

    ``(P_sites / width) * 1e6 / sum(P_sites / width)`` over ORFs with a finite
    assigned P_sites (ORFquant excludes ``NA`` P_sites from the normaliser).
    """
    ps = orfs["p_sites_norm"].to_numpy(dtype=float)
    widths = (orfs["end"] - orfs["start"] + 1).to_numpy(dtype=float)
    orfs["orfs_pM"] = orfs_pm(ps, widths)
    return orfs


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
    return {
        tx: annotation.genetic_codes.get(sn, "1")
        for tx, sn in annotation.seqname_by_tx.items()
    }


def _attach_gene_info(orfs: pd.DataFrame, annotation: Annotation) -> pd.DataFrame:
    return orfs.merge(annotation.tx_gene, on="transcript_id", how="left")


def _empty_result_frame() -> pd.DataFrame:
    return pd.DataFrame(
        columns=["orf_id", "transcript_id", "start", "end", "frame",
                 "start_codon", "protein", "p_sites", "pval", "fstat",
                 "in_frame_fraction", "category_tx"]
    )
