"""ORF enumeration in a transcript sequence.

Port of ORFquant's ``get_orfs`` (``orfquant.R`` line 47). For each of the three
reading frames, find every start codon and pair it with the nearest downstream
in-frame stop. ORF ranges are in **1-based transcript coordinates and exclude the
stop codon** (width is always a multiple of 3), exactly as ORFquant does.

ORFquant detects starts as ``translate(...) == "M"``, i.e. **ATG only** under the
standard code (``canonical_start_only=True``). We expose ``start_codons`` so a
caller can enable near-cognate starts (CTG/GTG/TTG) for uORF discovery.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .sequence import genetic_code, translate


def find_orfs(
    transcript_id: str,
    seq: str,
    start_codons: tuple[str, ...] = ("ATG",),
    table_id: str = "1",
    get_all_starts: bool = True,
    min_aa: int = 1,
) -> pd.DataFrame:
    """Enumerate ORFs in one transcript sequence.

    Parameters
    ----------
    transcript_id : str
        Used to build ``orf_id = "<transcript_id>_<start>_<end>"``.
    seq : str
        Spliced transcript sequence, 5'->3'.
    start_codons : tuple[str, ...]
        Start codons to accept. Default ``("ATG",)`` reproduces ORFquant's
        canonical-start behaviour; pass ``("ATG","CTG","GTG","TTG")`` for
        near-cognate uORF discovery.
    table_id : str
        NCBI genetic-code table id (selects the stop codons).
    get_all_starts : bool
        If True (ORFquant default) keep every nested start; if False keep only the
        most upstream start per stop (the longest ORF).
    min_aa : int
        Minimum ORF length in codons (start..last-sense inclusive). ORFquant keeps
        even a start-immediately-before-stop ORF (min 1 codon by default).

    Returns
    -------
    pandas.DataFrame
        Columns ``[orf_id, transcript_id, start, end, frame, start_codon]``,
        sorted by (frame, start). Empty frame -> no rows for that frame.
    """
    s = seq.upper()
    n = len(s)
    code = genetic_code(table_id)
    starts_set = set(start_codons)

    rows: list[tuple[str, str, int, int, int, str]] = []
    for u in range(3):
        # codon j (0-based) at 1-based nt [u+3j+1, u+3j+3]
        n_codons = (n - u) // 3
        if n_codons <= 0:
            continue
        codons = [s[u + 3 * j : u + 3 * j + 3] for j in range(n_codons)]
        is_stop = np.array([code.get(c) == "*" for c in codons])
        stop_idx = np.flatnonzero(is_stop)  # 0-based codon indices of stops

        per_stop_best: dict[int, tuple[int, int, int, str]] = {}
        for j, codon in enumerate(codons):
            if codon not in starts_set:
                continue
            # nearest downstream in-frame stop
            k_arr = stop_idx[stop_idx > j]
            if k_arr.size == 0:
                continue  # ORFquant drops starts with no downstream stop
            k = int(k_arr[0])
            if (k - j) < min_aa:
                continue
            start_pos = u + 3 * j + 1  # 1-based, first nt of start codon
            end_pos = u + 3 * k  # 1-based, last nt before the stop codon
            rec = (start_pos, end_pos, u, codon)
            if get_all_starts:
                rows.append((f"{transcript_id}_{start_pos}_{end_pos}",
                             transcript_id, start_pos, end_pos, u, codon))
            else:
                # keep the most upstream start (smallest start_pos) per stop
                prev = per_stop_best.get(k)
                if prev is None or start_pos < prev[0]:
                    per_stop_best[k] = rec
        if not get_all_starts:
            for start_pos, end_pos, frame, codon in per_stop_best.values():
                rows.append((f"{transcript_id}_{start_pos}_{end_pos}",
                             transcript_id, start_pos, end_pos, frame, codon))

    df = pd.DataFrame(
        rows,
        columns=["orf_id", "transcript_id", "start", "end", "frame", "start_codon"],
    )
    if get_all_starts:
        # rows are appended frame-major and start-ascending within each frame,
        # i.e. already in (frame, start) order — skip the redundant sort/copy.
        return df
    return df.sort_values(["frame", "start"]).reset_index(drop=True)


def orf_protein(seq: str, start: int, end: int, table_id: str = "1") -> str:
    """Translate an ORF range (1-based, stop-exclusive) to protein (no ``*``)."""
    return translate(seq[start - 1 : end], table_id=table_id, to_stop=False)
