"""Splice-aware coordinate mapping between transcript and genome space.

Replaces ORFquant's ``GenomicFeatures`` primitives
(``mapToTranscripts`` / ``mapFromTranscripts`` / ``pmapToTranscripts``) with
explicit NumPy/Python. This is the machinery that makes ORFquant splice-aware and
distinguishes it from transcriptome-space tools like RiboStan.

Conventions
-----------
- All coordinates 1-based, closed.
- ``exons`` is a list of ``(start, end)`` genomic intervals **in transcript
  (5'->3') order**: ascending genomic coordinate on ``+``, descending on ``-``.
- Transcript coordinates run 1..(sum of exon widths).
"""

from __future__ import annotations


def exon_widths(exons: list[tuple[int, int]]) -> list[int]:
    return [end - start + 1 for start, end in exons]


def transcript_length(exons: list[tuple[int, int]]) -> int:
    return sum(exon_widths(exons))


def _exon_tx_starts(exons: list[tuple[int, int]]) -> list[int]:
    """1-based transcript coordinate at which each exon begins (in tx order)."""
    starts, acc = [], 1
    for w in exon_widths(exons):
        starts.append(acc)
        acc += w
    return starts


def genome_pos_to_tx(pos: int, exons: list[tuple[int, int]], strand: str) -> int | None:
    """Map a genomic position to its 1-based transcript coordinate.

    Returns ``None`` if ``pos`` falls in an intron / outside the transcript.
    """
    tx_starts = _exon_tx_starts(exons)
    for (g_start, g_end), tx_start in zip(exons, tx_starts, strict=True):
        if g_start <= pos <= g_end:
            if strand == "+":
                return tx_start + (pos - g_start)
            return tx_start + (g_end - pos)
    return None


def tx_interval_to_genome(
    tx_start: int, tx_end: int, exons: list[tuple[int, int]], strand: str
) -> list[tuple[int, int]]:
    """Map a transcript-space interval to genome-space exon blocks.

    Splits across exon boundaries (introns), returning blocks sorted ascending by
    genomic start. Equivalent to ORFquant's ``from_tx_togen``
    (``mapFromTranscripts`` then ``setdiff(introns)``).
    """
    tx_starts = _exon_tx_starts(exons)
    widths = exon_widths(exons)
    blocks: list[tuple[int, int]] = []
    for (g_start, g_end), etx_start, w in zip(exons, tx_starts, widths, strict=True):
        etx_end = etx_start + w - 1
        lo = max(tx_start, etx_start)
        hi = min(tx_end, etx_end)
        if lo > hi:
            continue
        off_lo = lo - etx_start  # 0-based offset within exon (tx order)
        off_hi = hi - etx_start
        if strand == "+":
            blocks.append((g_start + off_lo, g_start + off_hi))
        else:
            blocks.append((g_end - off_hi, g_end - off_lo))
    return sorted(blocks)


def cds_tx_coords(
    cds_blocks: list[tuple[int, int]], exons: list[tuple[int, int]], strand: str
) -> tuple[int, int]:
    """Transcript-space ``(start, end)`` of a CDS given its genomic blocks.

    Mirrors ORFquant's ``cds_txs_coords`` (``pmapToTranscripts``): ``start`` is the
    transcript coordinate of the 5'-most CDS base, ``end`` of the 3'-most. The CDS
    is contiguous in transcript space, so ``end - start + 1`` is the CDS length.
    """
    if strand == "+":
        five_prime = min(s for s, _ in cds_blocks)
        three_prime = max(e for _, e in cds_blocks)
    else:
        five_prime = max(e for _, e in cds_blocks)
        three_prime = min(s for s, _ in cds_blocks)
    tx_a = genome_pos_to_tx(five_prime, exons, strand)
    tx_b = genome_pos_to_tx(three_prime, exons, strand)
    if tx_a is None or tx_b is None:
        raise ValueError("CDS boundary does not map into the transcript exons")
    return (min(tx_a, tx_b), max(tx_a, tx_b))


def exons_for_extract(
    exons: list[tuple[int, int]], seqname: str, strand: str
) -> list[tuple[str, int, int, str]]:
    """Convert ``(start, end)`` exon blocks (tx order) to sequence-extraction
    tuples ``(seqname, start, end, strand)`` for ``Genome.transcript_seq``."""
    return [(seqname, s, e, strand) for s, e in exons]
