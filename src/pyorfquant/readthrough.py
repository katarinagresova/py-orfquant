"""Stop-codon readthrough detection.

Port of ORFquant's ``get_reathr_seq`` / ``detect_readthrough`` (``orfquant.R``
895, 979). After a detected ORF's stop codon, translation may continue in the
same frame to the next in-frame stop (readthrough). This enumerates the
stop-to-stop segment past the ORF and tests its P-site coverage for 3-nt
periodicity, exactly as ORF detection does. Beta feature in ORFquant.

Coordinates: transcript-space, 1-based; ORF ``end`` is stop-exclusive (the last
sense-codon nt), so the stop codon occupies ``end+1 .. end+3``.
"""

from __future__ import annotations

import numpy as np

from .detect import _orf_pval
from .sequence import genetic_code


def readthrough_region(
    seq: str, orf_end: int, table_id: str = "1"
) -> tuple[int, int] | None:
    """Transcript-space ``(start, end)`` of the readthrough ORF past ``orf_end``.

    The region runs from the codon after the ORF's stop codon to (exclusive of)
    the next in-frame stop. Returns ``None`` if there is no downstream in-frame
    stop before the transcript end.
    """
    code = genetic_code(table_id)
    stops = {c for c, aa in code.items() if aa == "*"}
    start = orf_end + 4  # 1-based first nt after the stop codon (end+1..end+3)
    pos = start
    n = len(seq)
    while pos + 2 <= n:
        codon = seq[pos - 1 : pos + 2].upper()
        if codon in stops:
            end = pos - 1  # stop-exclusive: last sense-codon nt
            return (start, end) if end >= start else None
        pos += 3
    return None


def detect_readthrough(
    seq: str,
    orf_end: int,
    coverage: np.ndarray,
    table_id: str = "1",
    pval_cutoff: float = 0.05,
    cutoff_fr_ave: float = 0.5,
) -> dict | None:
    """Test the readthrough region past ``orf_end`` for periodic translation.

    Returns ``{"start", "end", "pval", "p_sites"}`` if a downstream in-frame
    region shows periodicity (``pval < pval_cutoff``), else ``None``.
    """
    region = readthrough_region(seq, orf_end, table_id=table_id)
    if region is None:
        return None
    start, end = region
    psit = np.asarray(coverage, dtype=float)[start - 1 : end]
    pval, _ = _orf_pval(psit, cutoff=cutoff_fr_ave)
    if np.isnan(pval) or pval >= pval_cutoff:
        return None
    return {"start": start, "end": end, "pval": float(pval), "p_sites": float(psit.sum())}
