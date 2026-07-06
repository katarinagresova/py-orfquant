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

import logging
import time

import numpy as np
import pandas as pd

from .intervals import cds_tx_coords
from .models import Annotation
from .sequence import Genome, translate

logger = logging.getLogger(__name__)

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

    Returns
    -------
    Annotation
    """
    circ = circular if circular is not None else DEFAULT_CIRC_SEQS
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

    genome.close()
    logger.info("load_annotation: %d transcripts (%d coding) across %d seqnames "
                "in %.1fs (stop_in_gtf=%s)",
                exons["transcript_id"].nunique(), len(cds_tx),
                exons["seqname"].nunique(), time.perf_counter() - t0, stop_in_gtf)
    return Annotation(
        exons=exons[["seqname", "start", "end", "strand", "transcript_id"]].reset_index(drop=True),
        cds=cds,
        cds_tx_coords=cds_tx,
        tx_gene=tx_gene,
        genetic_codes=genetic_codes,
        seqinfo=seqinfo,
        circular=frozenset(circ) & frozenset(seqinfo),
        stop_in_gtf=stop_in_gtf,
        fasta_path=fasta_path,
    )


def exon_blocks(annotation: Annotation, transcript_id: str) -> list[tuple[int, int]]:
    """Exon (start, end) blocks for a transcript in transcript (5'->3') order."""
    g = annotation.exons[annotation.exons["transcript_id"] == transcript_id]
    strand = g["strand"].iloc[0]
    return sorted(
        zip(g["start"].to_numpy(), g["end"].to_numpy(), strict=True),
        reverse=(strand == "-"),
    )


def transcript_sequence(annotation: Annotation, transcript_id: str, genome: Genome) -> str:
    """Spliced 5'->3' sequence of a transcript."""
    g = annotation.exons[annotation.exons["transcript_id"] == transcript_id]
    strand = g["strand"].iloc[0]
    seqname = g["seqname"].iloc[0]
    blocks = exon_blocks(annotation, transcript_id)
    return genome.transcript_seq([(seqname, s, e, strand) for s, e in blocks])
