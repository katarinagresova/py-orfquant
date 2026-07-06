"""Translated-ORF detection on a single transcript.

Faithful port of ORFquant's ``detect_translated_orfs`` inner loop
(``orfquant.R`` 404-587) with its helpers ``select_start`` (209) and
``calc_orf_pval`` (317):

1. enumerate candidate ORFs (:mod:`pyorfquant.orfs`, all ATG starts, 3 frames),
2. ``select_start``: keep one start per stop codon — the most 5' start with
   >=50% average in-frame P-sites in the stretch up to the next candidate start,
3. ``calc_orf_pval``: per surviving ORF, P-site sums (all/unique/unique+mismatch),
   in-frame fraction and the multitaper F-test p-value,
4. keep ORFs with ``pval < 0.05`` (raw; no multiple-testing correction, matching
   ORFquant).

Coverage vectors are transcript-space, 1-based; ORF ranges are stop-exclusive.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from .orfs import find_orfs, orf_protein
from .periodicity import fval_to_pvalue, take_fvals_spect

PVAL_CUTOFF = 0.05
CUTOFF_FR_AVE = 0.5
TAPERS = 24
TIME_BW = 12


def orf_coverage(coverage: np.ndarray, start: int, end: int) -> np.ndarray:
    """Slice an ORF's coverage from a transcript-space vector (1-based, stop-excl)."""
    return coverage[start - 1 : end]


def _frame_stats(psit: np.ndarray) -> tuple[float, float] | None:
    """``(ave_in_frame_fraction, in_frame_fraction)`` over a coverage stretch.

    ``ave`` is the mean of the frame-0 share across covered codons (ORFquant's
    ``infr_freq``); the second is the pooled frame-0 fraction (``infr``). Returns
    ``None`` if no codon carries signal. Codons are columns of a 3-row matrix
    filled column-major (frame 0 = row 0), matching R's ``matrix(x, nrow=3)``.
    """
    n = (len(psit) // 3) * 3
    if n == 0:
        return None
    m = psit[:n].reshape(3, -1, order="F")
    m = m[:, m.sum(axis=0) > 0]
    if m.shape[1] == 0:
        return None
    col_norm = m / m.sum(axis=0)
    return float(col_norm[0].mean()), float(m[0].sum() / m.sum())


def select_start(
    candidates: pd.DataFrame,
    cov: np.ndarray,
    cutoff: float | None = None,
    cutoff_ave: float = CUTOFF_FR_AVE,
) -> pd.DataFrame:
    """Collapse candidate ORFs to one start per stop codon (ORFquant ``select_start``).

    ``candidates`` has columns ``start, end, frame, ...`` (1-based, stop-excl).
    Keeps ORFs with >2 nonzero coverage positions and an average in-frame share
    above ``cutoff_ave`` (as a percent in the initial filter, matching the R
    quirk), then per stop picks the most 5' start whose stretch to the next
    candidate start is >=50% in-frame on average.
    """
    if candidates.empty:
        return candidates
    orfs = candidates.sort_values(["end", "start"]).reset_index(drop=True)
    kept_rows = []
    for r in orfs.itertuples(index=False):
        x = orf_coverage(cov, r.start, r.end)
        if (x > 0).sum() <= 2:
            continue
        fs = _frame_stats(x)
        if fs is None:
            continue
        ave_pct_fr = round(fs[0] * 100, 4)
        pct_fr = round(fs[1] * 100, 4)
        if cutoff is not None and pct_fr < cutoff:
            continue
        if cutoff_ave is not None and ave_pct_fr < cutoff_ave:
            continue
        kept_rows.append(r._asdict())
    if not kept_rows:
        return orfs.iloc[0:0]

    kept = pd.DataFrame(kept_rows)
    selected = []
    for _end, grp in kept.groupby("end"):
        grp = grp.sort_values("start").reset_index(drop=True)
        if len(grp) == 1:
            selected.append(grp.iloc[0])
            continue
        starts = grp["start"].to_numpy()
        chosen = len(grp) - 1  # default: most downstream start
        for cnt in range(len(grp)):
            psit = orf_coverage(cov, grp.at[cnt, "start"], grp.at[cnt, "end"])
            if cnt < len(grp) - 1:
                psit = psit[: starts[cnt + 1] - starts[cnt]]
            fs = _frame_stats(psit)
            if fs is None:
                continue
            if fs[0] >= cutoff_ave:
                chosen = cnt
                break
        selected.append(grp.iloc[chosen])
    return pd.DataFrame(selected).reset_index(drop=True)


def _orf_pval(psit: np.ndarray, cutoff: float = CUTOFF_FR_AVE) -> tuple[float, float]:
    """``(pval, fstat)`` for an ORF coverage stretch, gated as ORFquant.

    ``pval`` is ``NaN`` unless there are >2 nonzero positions and the in-frame
    fraction (rounded to 4 dp) exceeds ``cutoff``.
    """
    if (psit > 0).sum() <= 2 or psit.sum() <= 0:
        return float("nan"), float("nan")
    infr = round(float(psit[0::3].sum() / psit.sum()), 4)
    if infr <= cutoff:
        return float("nan"), float("nan")
    fstat, _ = take_fvals_spect(psit, k=TAPERS, nw=TIME_BW)
    return fval_to_pvalue(fstat, k=TAPERS), fstat


def detect_translated_orfs_in_tx(
    transcript_id: str,
    seq: str,
    coverage: np.ndarray,
    coverage_uniq: np.ndarray | None = None,
    coverage_uniq_mm: np.ndarray | None = None,
    table_id: str = "1",
    start_codons: tuple[str, ...] = ("ATG",),
    pval_cutoff: float = PVAL_CUTOFF,
    cutoff_fr_ave: float = CUTOFF_FR_AVE,
    uniq_signal: bool = False,
) -> pd.DataFrame:
    """Detect translated ORFs in one transcript (see module docstring).

    Parameters
    ----------
    transcript_id : str
    seq : str
        Spliced transcript sequence (5'->3').
    coverage : numpy.ndarray
        Transcript-space all-reads P-site coverage (length == len(seq)).
    coverage_uniq, coverage_uniq_mm : numpy.ndarray | None
        Unique and unique+mismatch coverage (default zeros).
    uniq_signal : bool
        Gate on ``pval_uniq`` instead of ``pval`` (ORFquant ``unique_reads``).

    Returns
    -------
    pandas.DataFrame
        Detected ORFs with periodicity and P-site columns, sorted by start.
    """
    cov = np.asarray(coverage, dtype=float)
    cov_u = (np.zeros_like(cov) if coverage_uniq is None
             else np.asarray(coverage_uniq, dtype=float))
    cov_umm = (np.zeros_like(cov) if coverage_uniq_mm is None
               else np.asarray(coverage_uniq_mm, dtype=float))

    candidates = find_orfs(
        transcript_id, seq, start_codons=start_codons,
        table_id=table_id, get_all_starts=True,
    )
    if candidates.empty:
        return _empty_detected()
    orfs = select_start(candidates, cov, cutoff_ave=cutoff_fr_ave)
    if orfs.empty:
        return _empty_detected()

    rows = []
    for c in orfs.itertuples(index=False):
        psit = orf_coverage(cov, c.start, c.end)
        psit_u = orf_coverage(cov_u, c.start, c.end)
        psit_umm = orf_coverage(cov_umm, c.start, c.end)
        pval, fstat = _orf_pval(psit, cutoff=cutoff_fr_ave)
        pval_uniq, _ = _orf_pval(psit_u, cutoff=cutoff_fr_ave)
        gate = pval_uniq if uniq_signal else pval
        if np.isnan(gate) or gate >= pval_cutoff:
            continue
        total = psit.sum()
        rows.append(
            {
                "orf_id": f"{transcript_id}_{c.start}_{c.end}",
                "transcript_id": transcript_id,
                "start": int(c.start),
                "end": int(c.end),
                "frame": int(c.frame),
                "start_codon": c.start_codon,
                "protein": orf_protein(seq, c.start, c.end, table_id=table_id),
                "p_sites": float(total),
                "p_sites_uniq": float(psit_u.sum()),
                "p_sites_uniq_mm": float(psit_umm.sum()),
                "pval": pval,
                "pval_uniq": pval_uniq,
                "fstat": fstat,
                "in_frame_fraction": (
                    round(float(psit[0::3].sum() / total), 4) if total > 0 else 0.0
                ),
            }
        )
    if not rows:
        return _empty_detected()
    return pd.DataFrame(rows).sort_values("start").reset_index(drop=True)


def _empty_detected() -> pd.DataFrame:
    return pd.DataFrame(
        columns=["orf_id", "transcript_id", "start", "end", "frame",
                 "start_codon", "protein", "p_sites", "p_sites_uniq",
                 "p_sites_uniq_mm", "pval", "pval_uniq", "fstat",
                 "in_frame_fraction"]
    )
