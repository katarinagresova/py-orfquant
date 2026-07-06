"""Typed containers for py-orfquant.

These replace ORFquant's untyped R ``list`` slots (the 23-slot
``GTF_annotation`` object, the per-region ``results`` list) with explicit,
documented dataclasses. Interval data is held as tidy ``pandas`` DataFrames
keyed by ``transcript_id`` / ``orf_id`` rather than S4 ``GRanges`` objects.

Coordinate contract (see ``docs/ALGORITHMS.md``): all intervals are **1-based,
closed** (start and end inclusive). Detected-ORF ranges are **stop-codon
exclusive**; annotated CDS ranges are **stop-codon inclusive**.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd

# ORF categories, transcript-space (see classify.py / ALGORITHMS.md §9).
ORF_CATEGORIES_TX = (
    "ORF_annotated",
    "N_extension",
    "N_truncation",
    "C_extension",
    "C_truncation",
    "uORF",
    "overl_uORF",
    "dORF",
    "overl_dORF",
    "nested_ORF",
    "NC_extension",
    "novel",
)

# Categories that describe translation *outside* the annotated CDS — the ones
# the lab specifically cares about.
OUT_OF_CDS_CATEGORIES = ("uORF", "overl_uORF", "dORF", "overl_dORF", "novel")


@dataclass
class Annotation:
    """Parsed genome annotation, the input to ORF detection.

    Reproduces the load-bearing slots of ORFquant's ``GTF_annotation`` in a
    tidy form. Genomic interval tables use columns
    ``[seqname, start, end, strand, transcript_id, exon_rank]``; transcript-space
    tables use ``[transcript_id, start, end]`` (strand always ``+``).

    Attributes
    ----------
    exons : pandas.DataFrame
        Exons per transcript, genome space (``exons_txs``).
    cds : pandas.DataFrame
        CDS exons per transcript, genome space, stop-*inclusive* (``cds_txs``).
    cds_tx_coords : pandas.DataFrame
        One row per coding transcript in transcript space:
        ``[transcript_id, start, end, width]`` (``cds_txs_coords``).
        ``start`` = 5'UTR length + 1; ``end`` includes the stop codon.
    tx_gene : pandas.DataFrame
        ``[transcript_id, gene_id, gene_name, gene_biotype, transcript_biotype]``
        (``trann``).
    genetic_codes : dict[str, str]
        seqname -> NCBI genetic-code id (``"1"`` standard, ``"2"`` vertebrate
        mito, ...).
    seqinfo : dict[str, int]
        seqname -> length.
    circular : frozenset[str]
        seqnames treated as circular (organellar/plasmid).
    stop_in_gtf : bool
        Whether the annotated CDS includes the stop codon (see OPEN_ISSUES A2).
    fasta_path : str | None
        Path to the indexed genome FASTA.

    Precomputed indices (built once in ``load_annotation``) that let the hot
    region/transcript loops avoid full-``exons``-table scans:

    exon_blocks_by_tx : dict[str, list[tuple[int, int]]]
        transcript_id -> exon ``(start, end)`` blocks in transcript (5'->3')
        order (ascending genomic on ``+``, descending on ``-``).
    strand_by_tx, seqname_by_tx : dict[str, str]
        transcript_id -> strand / seqname.
    tx_order : dict[str, int]
        transcript_id -> first-appearance index in the GTF (``exons`` row order),
        used for ORFquant's TxDb-ordered representative tie-break.
    exons_by_seq_strand : dict[tuple[str, str], tuple]
        ``(seqname, strand)`` -> ``(starts, ends, transcript_ids)`` numpy arrays
        sorted by ``start`` (for per-region exon slicing).
    """

    exons: pd.DataFrame
    cds: pd.DataFrame
    cds_tx_coords: pd.DataFrame
    tx_gene: pd.DataFrame
    genetic_codes: dict[str, str] = field(default_factory=dict)
    seqinfo: dict[str, int] = field(default_factory=dict)
    circular: frozenset[str] = field(default_factory=frozenset)
    stop_in_gtf: bool = True
    fasta_path: str | None = None
    exon_blocks_by_tx: dict[str, list[tuple[int, int]]] = field(default_factory=dict)
    strand_by_tx: dict[str, str] = field(default_factory=dict)
    seqname_by_tx: dict[str, str] = field(default_factory=dict)
    tx_order: dict[str, int] = field(default_factory=dict)
    exons_by_seq_strand: dict = field(default_factory=dict)

    def transcript_ids(self) -> list[str]:
        return list(self.exons["transcript_id"].unique())

    def coding_transcript_ids(self) -> list[str]:
        return list(self.cds_tx_coords["transcript_id"].unique())


@dataclass
class ORF:
    """A single detected ORF (transcript space), pre-quantification.

    Attributes
    ----------
    orf_id : str
        ``"<transcript_id>_<start>_<end>"`` (matches ORFquant's ``ORF_id_tr``).
    transcript_id : str
    start, end : int
        1-based transcript coordinates, **stop-codon exclusive**.
    frame : int
        Reading frame 0/1/2 of the start within the transcript.
    protein : str
        Translated amino-acid sequence (no trailing ``*``).
    p_sites : float
        Raw P-site count over the ORF (``P_sites_raw``).
    pval : float
        Multitaper periodicity p-value (``NaN`` if not tested).
    in_frame_fraction : float
        Fraction of P-sites at in-frame positions (``pct_fr``).
    """

    orf_id: str
    transcript_id: str
    start: int
    end: int
    frame: int
    protein: str = ""
    p_sites: float = 0.0
    pval: float = float("nan")
    in_frame_fraction: float = 0.0


@dataclass
class ORFquantResult:
    """Output of a run: detected ORFs with quantification and classification.

    ``orfs`` is a DataFrame with one row per detected ORF and columns spanning
    coordinates, ``protein``, quantification (``p_sites``, ``orf_pct_p_sites``,
    ``orfs_pM``), periodicity (``pval``, ``in_frame_fraction``) and classification
    (``category_tx``, ``category_tx_compatible``, ``category_gen``,
    ``nc_protein_isoform``, ``nmd_candidate``). ``genomic`` maps each ``orf_id``
    to its genome-space exon blocks.
    """

    orfs: pd.DataFrame
    genomic: dict[str, pd.DataFrame] = field(default_factory=dict)
