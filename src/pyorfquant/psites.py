"""P-site assignment from a genomic Ribo-seq BAM.

Port of ORFquant's ``prepare_for_ORFquant`` and the splice helpers
``get_ps_fromspliceplus`` / ``get_ps_fromsplicemin`` (``orfquant.R`` lines 3883,
3926, 3991). ORFquant works on **genomic** alignments and places the P-site
across splice junctions; this is the splice-aware machinery that a
transcriptome-space tool (RiboStan) does not need.

Status
------
``place_psite`` (the splice-aware placement, the numerically load-bearing part) is
implemented and unit-tested on synthetic CIGARs. The full BAM->tracks driver
(``psites_from_bam``) is scaffolded: it needs a **genomic** Ribo-seq BAM to
validate end-to-end (the only local BAM is transcriptomic). See
``docs/OPEN_ISSUES.md`` B1/B2.

Fixes applied vs ORFquant (logged in OPEN_ISSUES): offset table columns validated
as ``read_length``/``cutoff`` (A7); uniq_mm assignment bug (A8) avoided.
"""

from __future__ import annotations

import logging
import re
import time
from collections import defaultdict
from dataclasses import dataclass

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

_CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")

MAPQ_UNIQUE = 50  # ORFquant: mapq > 50 == uniquely mapped (line 4260)
MD_MISMATCH_MINLEN = 3  # ORFquant: nchar(MD) > 3 == has mismatch (line 4411)

# pysam CIGAR op codes
_OP_M, _OP_I, _OP_D, _OP_N, _OP_S, _OP_H, _OP_P, _OP_EQ, _OP_X = range(9)
_REF_CONSUMING = frozenset({_OP_M, _OP_D, _OP_N, _OP_EQ, _OP_X})
_MATCH_OPS = frozenset({_OP_M, _OP_EQ, _OP_X})
_QUERY_ALIGNED = frozenset({_OP_M, _OP_I, _OP_EQ, _OP_X})


def cigar_match_blocks(cigar: str, ref_start: int) -> list[tuple[int, int]]:
    """Genomic ``M`` blocks of an alignment (1-based closed), in genomic order.

    ``ref_start`` is the 1-based leftmost reference position. Soft/hard clips and
    insertions consume no reference; ``N``/``D`` advance it. ORFquant strips soft
    clips and drops reads containing ``I``/``D``; here we simply skip clips and
    advance over ``N``/``D`` so the function is reusable.
    """
    blocks: list[tuple[int, int]] = []
    pos = ref_start
    for length, op in _CIGAR_RE.findall(cigar):
        length = int(length)
        if op in ("M", "=", "X"):
            blocks.append((pos, pos + length - 1))
            pos += length
        elif op in ("N", "D"):
            pos += length
        # I, S, H, P consume no reference
    return blocks


def has_indel(cigar: str) -> bool:
    return "I" in cigar or "D" in cigar


def aligned_length(cigar: str) -> int:
    """Query length excluding soft clips (ORFquant's ``len_adj``, line 4245)."""
    total = 0
    for length, op in _CIGAR_RE.findall(cigar):
        if op in ("M", "I", "=", "X"):
            total += int(length)
    return total


def place_psite(
    blocks: list[tuple[int, int]], strand: str, offset: int
) -> int | None:
    """Place a P-site ``offset`` nt from the read's 5' end, splice-aware.

    Walks the matched blocks in 5'->3' order (ascending genomic on ``+``,
    descending on ``-``) and returns the genomic position ``offset`` nt into the
    read, or ``None`` if the offset exceeds the read's aligned length. This is the
    clean equivalent of ORFquant's ``get_ps_fromsplice{plus,min}`` plus the inline
    terminal-block handling.

    Parameters
    ----------
    blocks : list[(start, end)]
        Genomic ``M`` blocks, ascending genomic order.
    strand : {"+", "-"}
    offset : int
        0-based P-site offset from the 5' end of the read (the ``cutoff`` value).
    """
    ordered = blocks if strand == "+" else list(reversed(blocks))
    remaining = offset
    for start, end in ordered:
        width = end - start + 1
        if remaining < width:
            return start + remaining if strand == "+" else end - remaining
        remaining -= width
    return None


def read_offsets(path: str) -> pd.DataFrame:
    """Read a read-length -> P-site offset table.

    ORFquant's code reads columns ``read_length`` and ``cutoff`` (line 4346/4359),
    though its error message mislabels them (OPEN_ISSUES A7). We require those two
    names plus an optional third ``compartment`` column, and error clearly if the
    header is wrong.
    """
    df = pd.read_csv(path, sep="\t")
    if not {"read_length", "cutoff"}.issubset(df.columns):
        raise ValueError(
            f"offset table {path!r} must have columns 'read_length' and 'cutoff' "
            f"(got {list(df.columns)})"
        )
    if "compartment" not in df.columns:
        df["compartment"] = "nucl"
    return df[["read_length", "cutoff", "compartment"]]


def cigartuples_blocks(cigartuples, ref_start_1based: int) -> list[tuple[int, int]]:
    """Genomic ``M`` blocks (1-based closed) from pysam ``cigartuples``.

    Faster than the string path; used by the BAM driver. ``ref_start_1based`` is
    ``read.reference_start + 1``.
    """
    blocks: list[tuple[int, int]] = []
    pos = ref_start_1based
    for op, length in cigartuples:
        if op in _MATCH_OPS:
            blocks.append((pos, pos + length - 1))
            pos += length
        elif op in _REF_CONSUMING:  # N or D
            pos += length
    return blocks


def _offset_lookup(offsets: pd.DataFrame, circular: frozenset[str]):
    """Return ``(nucl_offsets, circ_offsets, circ_compartment_name)`` dicts.

    ORFquant splits the offset table by ``compartment``; ``nucl`` covers all
    standard (non-circular) chromosomes. A single non-``nucl`` compartment (if
    present) applies to circular contigs.
    """
    by_comp = {
        comp: dict(zip(grp["read_length"].astype(int), grp["cutoff"].astype(int),
                       strict=True))
        for comp, grp in offsets.groupby("compartment")
    }
    nucl = by_comp.get("nucl", {})
    circ_names = [c for c in by_comp if c != "nucl"]
    circ_comp = circ_names[0] if circ_names else "nucl"
    return nucl, by_comp.get(circ_comp, nucl), circ_comp


def _annotated_introns(annotation) -> pd.DataFrame:
    """Annotated introns (junctions), genome space, one row per unique intron.

    Columns ``[seqname, start, end, strand]``. Built from consecutive exons per
    transcript; matches ORFquant's ``GTF_annotation$junctions``.
    """
    ex = annotation.exons.sort_values(["transcript_id", "start"])
    rows = []
    for (_tx, seqname, strand), g in ex.groupby(
        ["transcript_id", "seqname", "strand"], sort=False
    ):
        starts = g["start"].to_numpy()
        ends = g["end"].to_numpy()
        order = np.argsort(starts)
        starts, ends = starts[order], ends[order]
        for i in range(len(starts) - 1):
            istart, iend = ends[i] + 1, starts[i + 1] - 1
            if iend >= istart:
                rows.append((seqname, int(istart), int(iend), strand))
    if not rows:
        return pd.DataFrame(columns=["seqname", "start", "end", "strand"])
    return (
        pd.DataFrame(rows, columns=["seqname", "start", "end", "strand"])
        .drop_duplicates()
        .reset_index(drop=True)
    )


@dataclass
class PsiteTracks:
    """Strand-specific width-1 P-site tracks (genome space).

    Each track is a DataFrame with columns ``[seqname, pos, strand, score]``
    (sorted by ``seqname, strand, pos``). ``junctions`` (if present) has columns
    ``[seqname, start, end, strand, reads, unique_reads]`` over annotated introns.
    """

    all: pd.DataFrame
    unique: pd.DataFrame
    unique_mm: pd.DataFrame
    junctions: pd.DataFrame | None = None

    def n_psites(self) -> int:
        return int(self.all["score"].sum()) if not self.all.empty else 0


def _tracks_to_frame(counts: dict[tuple[str, str, int], int]) -> pd.DataFrame:
    if not counts:
        return pd.DataFrame(columns=["seqname", "pos", "strand", "score"])
    rows = [(sn, pos, st, sc) for (sn, st, pos), sc in counts.items()]
    df = pd.DataFrame(rows, columns=["seqname", "pos", "strand", "score"])
    return df.sort_values(["seqname", "strand", "pos"]).reset_index(drop=True)


def psites_from_bam(
    bam_path: str,
    annotation,
    offsets: pd.DataFrame,
    region: str | None = None,
    count_junctions: bool = True,
) -> PsiteTracks:
    """Compute P-site tracks from a **genomic** Ribo-seq BAM.

    Port of ORFquant's ``prepare_for_ORFquant`` (``orfquant.R`` 3991). Per read:
    drop secondary/supplementary/duplicate/unmapped and any read with an ``I``/``D``
    in its CIGAR; the read length is the soft-clip-adjusted aligned length; the
    P-site offset for that length (``offsets`` table, ``nucl`` compartment for
    standard chromosomes) is placed splice-aware via :func:`place_psite`. Reads are
    tallied into three tracks: **all**, **unique** (``mapq > 50``) and
    **unique+mismatch** (``mapq > 50`` and ``len(MD) > 3``).

    Parameters
    ----------
    bam_path : str
        Coordinate-sorted, indexed genomic BAM.
    annotation : Annotation
        Provides the chromosomes to scan and (for junctions) annotated introns.
    offsets : pandas.DataFrame
        Columns ``read_length``, ``cutoff``, ``compartment`` (see
        :func:`read_offsets`).
    region : str | None
        Optional ``"chrom"`` or ``"chrom:start-end"`` to restrict the scan.
    count_junctions : bool
        Also count spliced-read support over annotated introns.

    Returns
    -------
    PsiteTracks
    """
    import pysam

    nucl_off, circ_off, _ = _offset_lookup(offsets, annotation.circular)
    circular = annotation.circular
    known_seqs = set(annotation.seqinfo)

    all_c: dict[tuple[str, str, int], int] = defaultdict(int)
    uniq_c: dict[tuple[str, str, int], int] = defaultdict(int)
    uniqmm_c: dict[tuple[str, str, int], int] = defaultdict(int)
    jun_all: dict[tuple[str, int, int, str], int] = defaultdict(int)
    jun_uniq: dict[tuple[str, int, int, str], int] = defaultdict(int)

    t0 = time.perf_counter()
    n_reads = 0
    logger.info("psites_from_bam: scanning reads from %s%s", bam_path,
                f" (region {region})" if region else "")
    with pysam.AlignmentFile(bam_path, "rb") as sf:
        bam_seqs = set(sf.references)
        if region is not None:
            fetch_iter = sf.fetch(region=region)
        else:
            scan = [s for s in known_seqs if s in bam_seqs]
            fetch_iter = _multi_fetch(sf, scan)
        for read in fetch_iter:
            n_reads += 1
            if n_reads % 5_000_000 == 0:
                logger.info("psites_from_bam:   %.1fM reads scanned (%.0fs)",
                            n_reads / 1e6, time.perf_counter() - t0)
            if read.is_secondary or read.is_supplementary or read.is_unmapped:
                continue
            if read.is_duplicate:
                continue
            seqname = read.reference_name
            if seqname not in known_seqs:
                continue
            cig = read.cigartuples
            if cig is None:
                continue
            aligned = 0
            has_indel = False
            has_splice = False
            for op, length in cig:
                if op == _OP_I or op == _OP_D:
                    has_indel = True
                    break
                if op == _OP_N:
                    has_splice = True
                if op in _QUERY_ALIGNED:
                    aligned += length
            if has_indel:
                continue
            strand = "-" if read.is_reverse else "+"
            mapq = read.mapping_quality
            # Junction counting is over all indel-free reads (independent of the
            # read-length -> offset lookup), matching ORFquant's summarizeJunctions.
            if count_junctions and has_splice:
                gpos = read.reference_start + 1
                for op, length in cig:
                    if op == _OP_N:
                        jkey = (seqname, gpos, gpos + length - 1, strand)
                        jun_all[jkey] += 1
                        if mapq > MAPQ_UNIQUE:
                            jun_uniq[jkey] += 1
                        gpos += length
                    elif op in _REF_CONSUMING:
                        gpos += length
            table = circ_off if seqname in circular else nucl_off
            offset = table.get(aligned)
            if offset is None:
                continue
            blocks = cigartuples_blocks(cig, read.reference_start + 1)
            pos = place_psite(blocks, strand, offset)
            if pos is None:
                continue
            md_len = len(str(read.get_tag("MD"))) if read.has_tag("MD") else 2
            key = (seqname, strand, pos)
            all_c[key] += 1
            if mapq > MAPQ_UNIQUE:
                uniq_c[key] += 1
                if md_len > MD_MISMATCH_MINLEN:
                    uniqmm_c[key] += 1

    junctions = None
    if count_junctions:
        junctions = _match_junctions(annotation, jun_all, jun_uniq)

    logger.info("psites_from_bam: %d reads -> %d all / %d unique / %d unique+mm "
                "P-site positions in %.1fs", n_reads, len(all_c), len(uniq_c),
                len(uniqmm_c), time.perf_counter() - t0)

    return PsiteTracks(
        all=_tracks_to_frame(all_c),
        unique=_tracks_to_frame(uniq_c),
        unique_mm=_tracks_to_frame(uniqmm_c),
        junctions=junctions,
    )


def _multi_fetch(sf, seqnames):
    for sn in seqnames:
        yield from sf.fetch(sn)


class GenomeCoverage:
    """Index a width-1 P-site track for fast per-transcript coverage.

    ORFquant maps genomic P-sites into transcript space with ``mapToTranscripts``
    then ``coverage()``. This does the same: positions are grouped by
    ``(seqname, strand)`` into sorted arrays once, then a transcript's exon blocks
    are sliced and mapped to transcript coordinates (splice-aware).
    """

    def __init__(self, track: pd.DataFrame):
        self._idx: dict[tuple[str, str], tuple[np.ndarray, np.ndarray]] = {}
        if track is None or track.empty:
            return
        for (sn, st), g in track.groupby(["seqname", "strand"], sort=False):
            pos = g["pos"].to_numpy()
            order = np.argsort(pos, kind="stable")
            self._idx[(sn, st)] = (pos[order], g["score"].to_numpy()[order])

    def coverage(
        self,
        seqname: str,
        exon_blocks: list[tuple[int, int]],
        strand: str,
        tx_len: int,
    ) -> np.ndarray:
        """Transcript-space P-site coverage vector (length ``tx_len``).

        ``exon_blocks`` are ``(start, end)`` genomic intervals in transcript
        (5'->3') order — ascending genomic on ``+``, descending on ``-``.
        """
        vec = np.zeros(tx_len, dtype=float)
        idx = self._idx.get((seqname, strand))
        if idx is None:
            return vec
        pos, score = idx
        tx_off = 1  # 1-based transcript coordinate at the 5' end of the block
        for g_start, g_end in exon_blocks:
            width = g_end - g_start + 1
            lo = np.searchsorted(pos, g_start, side="left")
            hi = np.searchsorted(pos, g_end, side="right")
            if hi > lo:
                block_pos = pos[lo:hi]
                block_sc = score[lo:hi]
                if strand == "+":
                    tx = tx_off + (block_pos - g_start)
                else:
                    tx = tx_off + (g_end - block_pos)
                np.add.at(vec, tx - 1, block_sc)
            tx_off += width
        return vec

    def interval_sum(self, seqname: str, start: int, end: int, strand: str) -> float:
        """Total P-site score within genomic ``[start, end]`` on ``strand``."""
        idx = self._idx.get((seqname, strand))
        if idx is None:
            return 0.0
        pos, score = idx
        lo = np.searchsorted(pos, start, side="left")
        hi = np.searchsorted(pos, end, side="right")
        return float(score[lo:hi].sum()) if hi > lo else 0.0

    def interval_count(self, seqname: str, start: int, end: int, strand: str) -> int:
        """Number of distinct P-site positions within ``[start, end]`` on ``strand``.

        This is what ORFquant's region gate uses (``summarizeOverlaps`` counts
        P-site ranges, not score).
        """
        idx = self._idx.get((seqname, strand))
        if idx is None:
            return 0
        pos, _ = idx
        lo = np.searchsorted(pos, start, side="left")
        hi = np.searchsorted(pos, end, side="right")
        return int(hi - lo)


def _match_junctions(annotation, jun_all, jun_uniq) -> pd.DataFrame:
    """Annotate observed junction counts onto annotated introns (ORFquant keeps
    only annotated junctions in ``for_ORFquant$junctions``)."""
    ann = _annotated_introns(annotation)
    if ann.empty:
        ann["reads"] = pd.Series(dtype=int)
        ann["unique_reads"] = pd.Series(dtype=int)
        return ann
    reads = [
        jun_all.get((r.seqname, int(r.start), int(r.end), r.strand), 0)
        for r in ann.itertuples(index=False)
    ]
    ureads = [
        jun_uniq.get((r.seqname, int(r.start), int(r.end), r.strand), 0)
        for r in ann.itertuples(index=False)
    ]
    ann = ann.copy()
    ann["reads"] = reads
    ann["unique_reads"] = ureads
    return ann.sort_values(["seqname", "strand", "start"]).reset_index(drop=True)
