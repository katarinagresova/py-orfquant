"""Annotation loading: GTF + genome FASTA -> the :class:`Annotation` model.

Reproduces the load-bearing parts of ORFquant's ``prepare_annotation_files`` /
``load_annotation`` (``orfquant.R`` lines 3356, 3423) without TxDb/BSgenome: we
parse the GTF directly and index the FASTA with pysam.

Produced:
- per-transcript exon and CDS blocks (genome space),
- transcript-space CDS coordinates (``cds_tx_coords``),
- transcript<->gene table with biotypes (``trann``),
- per-chromosome genetic code selection,
- ``stop_in_gtf`` detection (does the annotated CDS include the stop codon?).

Coordinate contract: 1-based closed intervals throughout.
"""

from __future__ import annotations

import hashlib
import logging
import os
import pickle
import time

import numpy as np
import pandas as pd

from .intervals import cds_tx_coords
from .models import Annotation
from .sequence import Genome, translate

logger = logging.getLogger(__name__)

# Bump when the Annotation structure or the parse changes so stale caches are
# ignored (the version is part of the cache filename).
_ANNOTATION_CACHE_VERSION = 1


def _annotation_cache_path(cache_dir, gtf_path, fasta_path, circ) -> str:
    """Cache filename keyed by GTF/FASTA path, mtime, size and circular set."""
    parts = [f"v{_ANNOTATION_CACHE_VERSION}"]
    for p in (gtf_path, fasta_path):
        ap = os.path.abspath(p)
        try:
            st = os.stat(ap)
            parts.append(f"{ap}:{st.st_mtime_ns}:{st.st_size}")
        except OSError:
            parts.append(ap)
    parts.append(",".join(sorted(circ)))
    key = hashlib.sha1("|".join(parts).encode()).hexdigest()[:16]
    stem = os.path.splitext(os.path.basename(gtf_path))[0]
    return os.path.join(cache_dir, f"{stem}.pyorfquant-ann.{key}.pkl")

DEFAULT_CIRC_SEQS = frozenset(
    {
        "chrM", "MT", "MtDNA", "mit", "Mito", "mitochondrion",
        "dmel_mitochondrion_genome", "Pltd", "ChrC", "Pt", "chloroplast",
        "Chloro", "2micron", "2-micron", "2uM", "Mt", "mitochondrion_genome",
    }
)

# ORFquant's per-chromosome genetic-code selection (prepare_annotation_files
# lines 3680-3691).
_MITO_VERT = {"chrM", "MT", "MtDNA", "mit", "mitochondrion"}


def _genetic_code_for(seqname: str) -> str:
    if seqname in _MITO_VERT:
        return "2"
    if seqname == "Mito":
        return "3"
    if seqname == "dmel_mitochondrion_genome":
        return "5"
    return "1"


_ATTR_KEYS = (
    "transcript_id", "gene_id", "gene_name",
    "gene_type", "gene_biotype", "transcript_type", "transcript_biotype",
)


def _parse_attributes(attr: str) -> dict[str, str]:
    """Parse a GTF (GFF2) attribute column: ``key "value"; ...``."""
    out: dict[str, str] = {}
    for field in attr.strip().split(";"):
        field = field.strip()
        if not field:
            continue
        key, _, value = field.partition(" ")
        if key in _ATTR_KEYS:
            out[key] = value.strip().strip('"')
    return out


def read_gtf(gtf_path: str) -> pd.DataFrame:
    """Read a GTF into a tidy DataFrame of ``exon``, ``CDS`` and ``stop_codon``.

    Columns: ``seqname, source, type, start, end, strand, transcript_id,
    gene_id, gene_name, gene_biotype, transcript_biotype``. Only ``exon``,
    ``CDS`` and ``stop_codon`` rows are kept (the stop codon is a separate GTF
    feature in GENCODE/Ensembl and is folded into the CDS on load, matching
    ``makeTxDbFromGFF``).
    """
    raw = pd.read_csv(
        gtf_path,
        sep="\t",
        comment="#",
        header=None,
        names=["seqname", "source", "type", "start", "end",
               "score", "strand", "frame", "attribute"],
        dtype={"seqname": str, "start": np.int64, "end": np.int64, "strand": str},
    )
    raw = raw[raw["type"].isin(["exon", "CDS", "stop_codon"])].copy()
    attrs = raw["attribute"].map(_parse_attributes)
    raw["transcript_id"] = attrs.map(lambda d: d.get("transcript_id"))
    raw["gene_id"] = attrs.map(lambda d: d.get("gene_id"))
    raw["gene_name"] = attrs.map(lambda d: d.get("gene_name"))
    raw["gene_biotype"] = attrs.map(
        lambda d: d.get("gene_biotype") or d.get("gene_type") or "no_type"
    )
    raw["transcript_biotype"] = attrs.map(
        lambda d: d.get("transcript_biotype") or d.get("transcript_type") or "no_type"
    )
    return raw.drop(columns=["score", "frame", "attribute", "source"])


def _blocks(df: pd.DataFrame, strand: str) -> list[tuple[int, int]]:
    """Return (start, end) blocks for one transcript in transcript (5'->3') order."""
    pairs = list(zip(df["start"].to_numpy(), df["end"].to_numpy(), strict=True))
    return sorted(pairs, reverse=(strand == "-"))


def _merge_adjacent(blocks: list[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping/abutting (start, end) intervals, ascending genomic order.

    Used to fold ``stop_codon`` features into the CDS: GENCODE lists the stop
    codon separately, immediately 3' of the last CDS block, so merging extends
    the CDS by 3 nt (matching ``makeTxDbFromGFF``'s TxDb CDS, which includes the
    stop). A stop split across a splice junction stays two blocks.
    """
    if not blocks:
        return []
    ordered = sorted(blocks)
    merged = [ordered[0]]
    for s, e in ordered[1:]:
        ps, pe = merged[-1]
        if s <= pe + 1:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


def load_annotation(
    gtf_path: str,
    fasta_path: str,
    circular: frozenset[str] | None = None,
    cache_dir: str | None = None,
) -> Annotation:
    """Build an :class:`Annotation` from a GTF and an indexed genome FASTA.

    Parameters
    ----------
    gtf_path : str
        Path to a GTF with ``exon`` and ``CDS`` features.
    fasta_path : str
        Path to an indexed genome FASTA (``.fai`` created if missing).
    circular : frozenset[str] | None
        seqnames to treat as circular (default: organellar contigs).
    cache_dir : str | None
        If given, cache the parsed :class:`Annotation` there (one pickle keyed by
        GTF/FASTA path + mtime + size). A matching cache is loaded in a few
        seconds instead of re-parsing the GTF; it is rebuilt automatically when
        either input changes. Set to ``None`` (default) to disable caching.

    Returns
    -------
    Annotation
    """
    circ = circular if circular is not None else DEFAULT_CIRC_SEQS
    cache_path = None
    if cache_dir is not None:
        cache_path = _annotation_cache_path(cache_dir, gtf_path, fasta_path, circ)
        if os.path.exists(cache_path):
            try:
                with open(cache_path, "rb") as fh:
                    ann = pickle.load(fh)
                logger.info("load_annotation: loaded cached annotation %s",
                            cache_path)
                return ann
            except Exception as exc:  # corrupt/stale cache -> rebuild
                logger.warning("load_annotation: ignoring unreadable cache %s (%s)",
                               cache_path, exc)

    t0 = time.perf_counter()
    logger.info("load_annotation: parsing GTF %s", gtf_path)
    feats = read_gtf(gtf_path)
    logger.info("load_annotation: parsed %d GTF feature rows in %.1fs",
                len(feats), time.perf_counter() - t0)

    exons = feats[feats["type"] == "exon"].copy()
    # Fold stop_codon features into the CDS (TxDb / makeTxDbFromGFF convention:
    # the CDS includes the stop codon). Consumers see one CDS per transcript.
    cds_src = feats[feats["type"].isin(["CDS", "stop_codon"])]

    # transcript <-> gene table (trann)
    tx_gene = (
        feats[["transcript_id", "gene_id", "gene_name",
               "gene_biotype", "transcript_biotype"]]
        .dropna(subset=["transcript_id"])
        .drop_duplicates("transcript_id")
        .reset_index(drop=True)
    )

    genome = Genome(fasta_path, circular=set(circ))
    seqinfo = dict(genome.lengths)

    # transcript-space CDS coordinates + stop_in_gtf detection
    strand_by_tx = exons.groupby("transcript_id")["strand"].first().to_dict()
    seqname_by_tx = exons.groupby("transcript_id")["seqname"].first().to_dict()
    cds_rows: list[tuple[str, int, int, int]] = []
    cds_geno_rows: list[tuple[str, int, int, str, str]] = []
    stop_votes: list[bool] = []
    exon_blocks_by_tx: dict[str, list[tuple[int, int]]] = {}

    for tx, g in exons.groupby("transcript_id", sort=False):
        exon_blocks_by_tx[tx] = _blocks(g, strand_by_tx[tx])

    for tx, g in cds_src.groupby("transcript_id", sort=False):
        strand = strand_by_tx.get(tx, "+")
        seqname = seqname_by_tx.get(tx, g["seqname"].iloc[0])
        # merge CDS + stop_codon into contiguous genomic blocks, then tx order
        merged = _merge_adjacent(
            list(zip(g["start"].to_numpy(), g["end"].to_numpy(), strict=True))
        )
        cds_blocks = sorted(merged, reverse=(strand == "-"))
        exon_blocks = exon_blocks_by_tx.get(tx)
        if exon_blocks is None:
            continue
        try:
            tx_start, tx_end = cds_tx_coords(cds_blocks, exon_blocks, strand)
        except ValueError:
            continue
        width = tx_end - tx_start + 1
        cds_rows.append((tx, tx_start, tx_end, width))
        for s, e in sorted(merged):
            cds_geno_rows.append((seqname, s, e, strand, tx))
        # stop_in_gtf vote: does the last codon of the annotated CDS translate to *?
        code = _genetic_code_for(seqname)
        last_codon_seq = genome.transcript_seq(
            [(seqname, s, e, strand) for s, e in cds_blocks]
        )[-3:]
        stop_votes.append(translate(last_codon_seq, table_id=code) == "*")

    cds_tx = pd.DataFrame(cds_rows, columns=["transcript_id", "start", "end", "width"])
    cds = pd.DataFrame(
        cds_geno_rows, columns=["seqname", "start", "end", "strand", "transcript_id"]
    )
    stop_in_gtf = bool(np.mean(stop_votes) > 0.5) if stop_votes else True

    genetic_codes = {sn: _genetic_code_for(sn) for sn in exons["seqname"].unique()}

    exons_out = exons[
        ["seqname", "start", "end", "strand", "transcript_id"]
    ].reset_index(drop=True)

    # Indices for the hot loops (see Annotation docstring): first-appearance
    # transcript order (GTF row order — must match the old _annotation_order), and
    # per-(seqname, strand) exon arrays sorted by start for per-region slicing.
    tx_order = {
        t: i
        for i, t in enumerate(dict.fromkeys(exons_out["transcript_id"].tolist()))
    }
    exons_by_seq_strand: dict[tuple[str, str], tuple] = {}
    ex_sorted = exons_out.sort_values(
        ["seqname", "strand", "start"], kind="stable"
    )
    for (sn, st), g in ex_sorted.groupby(["seqname", "strand"], sort=False):
        exons_by_seq_strand[(sn, st)] = (
            g["start"].to_numpy(),
            g["end"].to_numpy(),
            g["transcript_id"].to_numpy(),
        )

    genome.close()
    logger.info("load_annotation: %d transcripts (%d coding) across %d seqnames "
                "in %.1fs (stop_in_gtf=%s)",
                exons["transcript_id"].nunique(), len(cds_tx),
                exons["seqname"].nunique(), time.perf_counter() - t0, stop_in_gtf)
    ann = Annotation(
        exons=exons_out,
        cds=cds,
        cds_tx_coords=cds_tx,
        tx_gene=tx_gene,
        genetic_codes=genetic_codes,
        seqinfo=seqinfo,
        circular=frozenset(circ) & frozenset(seqinfo),
        stop_in_gtf=stop_in_gtf,
        fasta_path=fasta_path,
        exon_blocks_by_tx=exon_blocks_by_tx,
        strand_by_tx=strand_by_tx,
        seqname_by_tx=seqname_by_tx,
        tx_order=tx_order,
        exons_by_seq_strand=exons_by_seq_strand,
    )
    if cache_path is not None:
        try:
            os.makedirs(cache_dir, exist_ok=True)
            tmp = f"{cache_path}.tmp{os.getpid()}"
            with open(tmp, "wb") as fh:
                pickle.dump(ann, fh, protocol=pickle.HIGHEST_PROTOCOL)
            os.replace(tmp, cache_path)  # atomic: safe under concurrent samples
            logger.info("load_annotation: cached annotation -> %s", cache_path)
        except Exception as exc:  # caching is best-effort
            logger.warning("load_annotation: could not write cache %s (%s)",
                           cache_path, exc)
    return ann


def exon_blocks(annotation: Annotation, transcript_id: str) -> list[tuple[int, int]]:
    """Exon (start, end) blocks for a transcript in transcript (5'->3') order.

    Uses the precomputed ``exon_blocks_by_tx`` index (O(1) lookup) instead of a
    full-``exons``-table scan; falls back to a scan if the index is absent (e.g.
    a hand-built :class:`Annotation`).
    """
    blocks = annotation.exon_blocks_by_tx.get(transcript_id)
    if blocks is not None:
        return blocks
    g = annotation.exons[annotation.exons["transcript_id"] == transcript_id]
    strand = g["strand"].iloc[0]
    return sorted(
        zip(g["start"].to_numpy(), g["end"].to_numpy(), strict=True),
        reverse=(strand == "-"),
    )


def transcript_sequence(annotation: Annotation, transcript_id: str, genome: Genome) -> str:
    """Spliced 5'->3' sequence of a transcript."""
    blocks = exon_blocks(annotation, transcript_id)
    strand = annotation.strand_by_tx.get(transcript_id)
    seqname = annotation.seqname_by_tx.get(transcript_id)
    if strand is None or seqname is None:
        g = annotation.exons[annotation.exons["transcript_id"] == transcript_id]
        strand = g["strand"].iloc[0]
        seqname = g["seqname"].iloc[0]
    return genome.transcript_seq([(seqname, s, e, strand) for s, e in blocks])
