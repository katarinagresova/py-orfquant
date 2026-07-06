"""ORF quantification (deconvolution of overlapping ORFs).

Port of ORFquant's ``select_quantify_ORFs`` (``orfquant.R`` line 1157). ORFquant
does **not** use EM; multimappers are pre-weighted in the P-site ``score`` and
``P_sites_uniq`` holds unique reads. The default deconvolution is:

1. build per-region features (disjoint exon bins + junctions; junction coverage
   uses a fixed length of 60),
2. remove nested ORFs and greedily select a covering set,
3. unique-feature ratio ``unqs[i] = min(1, mean(cov[unique feats]) /
   mean(cov[all feats]))`` = the fraction of an ORF's coverage attributable to it,
4. ``total_Psites`` group normalisation: rescale each connected ORF group so the
   assigned P-sites sum to the observed feature P-sites,
5. ``P_sites[i] = P_sites_raw[i] * min(1, final_scale * unqs[i])``; then per-gene
   percentages and a TPM-like ``ORFs_pM``.

Status: the load-bearing equations are documented and the single-ORF /
non-overlapping case is implemented below. The full multi-ORF group deconvolution
(steps 2 and 4) is scaffolded and needs end-to-end fixtures to validate
(``docs/OPEN_ISSUES.md`` B3). An optional L-BFGS-B ``optimiz`` fit (off by default
in ORFquant) is a future addition (B6).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

JUNCTION_COV_LEN = 60  # ORFquant: junction coverage denominator (line 1552)


def unique_feature_ratio(cov_unique: np.ndarray, cov_all: np.ndarray) -> float:
    """``min(1, mean(cov_unique) / mean(cov_all))`` (ORFquant line 1556).

    The fraction of an ORF's P-site coverage attributable to it alone. ``NaN`` if
    the ORF has no unique feature (``cov_unique`` empty).
    """
    if cov_unique.size == 0:
        return float("nan")
    denom = cov_all.mean()
    if denom == 0:
        return float("nan")
    return min(1.0, float(cov_unique.mean() / denom))


def orfs_pm(p_sites: np.ndarray, widths: np.ndarray) -> np.ndarray:
    """TPM-like ORF density: ``(P_sites / width)`` normalised to 1e6."""
    density = np.divide(p_sites, widths, out=np.zeros_like(p_sites, dtype=float),
                        where=widths > 0)
    total = density.sum()
    return density * 1e6 / total if total > 0 else density


def quantify_nonoverlapping(orfs: pd.DataFrame) -> pd.DataFrame:
    """Quantify ORFs that do not share features (single-ORF-per-locus case).

    Assigns ``P_sites = P_sites_raw`` (scale 1), per-gene ``orf_pct_p_sites`` and
    ``orfs_pM``. This is the exact ORFquant result when every ORF has a unique
    feature set; the general overlapping case is scaffolded (see module docstring).
    """
    out = orfs.copy()
    out["p_sites_norm"] = out["p_sites"]
    widths = (out["end"] - out["start"] + 1).to_numpy(dtype=float)
    out["orfs_pM"] = orfs_pm(out["p_sites"].to_numpy(dtype=float), widths)
    gene_key = "gene_id" if "gene_id" in out.columns else "transcript_id"
    out["orf_pct_p_sites"] = (
        out.groupby(gene_key)["p_sites_norm"]
        .transform(lambda s: 100 * s / s.sum() if s.sum() > 0 else 0.0)
    )
    return out


def quantify_orfs(orfs: pd.DataFrame) -> pd.DataFrame:
    """Attach ORFquant quantification columns to detected ORFs.

    Adds ``p_sites_norm`` (assigned P-sites), per-gene ``orf_pct_p_sites`` and a
    transcriptome-wide ``orfs_pM`` (ORFquant's ``ORFs_pM``:
    ``P_sites/width`` scaled to 1e6). For genes with a single ORF (the common
    case, and every ORF in the chr22 fixture) the assignment is exact:
    ``p_sites_norm == p_sites`` and ``orf_pct_p_sites == 100``. Genes with
    several overlapping ORFs use the unique-feature/``total_Psites``
    deconvolution — see :func:`deconvolve_overlapping` (tracked in OPEN_ISSUES B3).

    Requires columns ``p_sites``, ``start``, ``end`` and one of ``gene_id`` /
    ``transcript_id``.
    """
    if orfs.empty:
        out = orfs.copy()
        for col in ("p_sites_norm", "orf_pct_p_sites", "orfs_pM"):
            out[col] = pd.Series(dtype=float)
        return out
    out = orfs.copy()
    out["p_sites_norm"] = out["p_sites"].astype(float)
    gene_key = "gene_id" if "gene_id" in out.columns else "transcript_id"
    out["orf_pct_p_sites"] = out.groupby(gene_key)["p_sites_norm"].transform(
        lambda s: 100.0 * s / s.sum() if s.sum() > 0 else 0.0
    )
    widths = (out["end"] - out["start"] + 1).to_numpy(dtype=float)
    out["orfs_pM"] = orfs_pm(out["p_sites_norm"].to_numpy(dtype=float), widths)
    return out


def deconvolve_overlapping(
    orf_p_sites: dict[str, float],
    features: list[dict],
) -> dict[str, float]:
    """Assign P-sites to overlapping ORFs (ORFquant ``total_Psites`` scaling).

    Implements the load-bearing core of ORFquant's ``select_quantify_ORFs``
    (``orfquant.R`` 1533-1964) for a group of ORFs that share P-site features:

    1. per-feature coverage ``cov = reads / length`` (junction length fixed at
       :data:`JUNCTION_COV_LEN`),
    2. unique-feature ratio ``unqs[i] = min(1, mean(cov over i's unique features)
       / mean(cov over all i's features))``,
    3. ``total_Psites`` group normalisation: for each connected ORF group (ORFs
       linked by a shared feature) rescale so assigned P-sites sum to the group's
       observed **exon**-feature reads:
       ``scale = sum(exon reads) / sum(unqs[i] * P_raw[i])``,
       ``P_sites[i] = P_raw[i] * min(1, scale * unqs[i])``.

    Parameters
    ----------
    orf_p_sites : dict[str, float]
        ``orf_id -> raw P-site count`` (``P_sites_raw``).
    features : list[dict]
        Each feature: ``{"orfs": set[str], "reads": float, "length": int,
        "is_junction": bool}``. ``orfs`` is the set of ORFs the feature belongs
        to; a feature owned by a single ORF is that ORF's *unique* feature.

    Returns
    -------
    dict[str, float]
        ``orf_id -> assigned P_sites``.

    Notes
    -----
    The NA/all-zero imputation fallbacks (``unqs_adj``) and the iterative
    per-ORF-percentage cutoff filtering in ORFquant are not reproduced here;
    they only reshape borderline low-coverage ORFs. See ``docs/OPEN_ISSUES.md``.
    """
    orf_ids = list(orf_p_sites)
    # per-feature coverage and per-ORF feature memberships
    for f in features:
        length = JUNCTION_COV_LEN if f.get("is_junction") else max(f["length"], 1)
        f["cov"] = f["reads"] / length

    all_feats: dict[str, list[dict]] = {o: [] for o in orf_ids}
    uniq_feats: dict[str, list[dict]] = {o: [] for o in orf_ids}
    for f in features:
        for o in f["orfs"]:
            if o in all_feats:
                all_feats[o].append(f)
        if len(f["orfs"]) == 1:
            (o,) = f["orfs"]
            if o in uniq_feats:
                uniq_feats[o].append(f)

    unqs: dict[str, float] = {}
    for o in orf_ids:
        allf = all_feats[o]
        uf = uniq_feats[o]
        if not allf or not uf:
            unqs[o] = float("nan")
            continue
        denom = np.mean([f["cov"] for f in allf])
        if not denom:
            unqs[o] = float("nan")
            continue
        unqs[o] = min(1.0, float(np.mean([f["cov"] for f in uf]) / denom))

    # connected ORF groups (share any feature)
    groups = _connected_orf_groups(orf_ids, features)

    assigned: dict[str, float] = {}
    for grp in groups:
        grp_set = set(grp)
        exon_reads = sum(
            f["reads"] for f in features
            if not f.get("is_junction") and (f["orfs"] & grp_set)
        )
        adj = sum(
            (0.0 if np.isnan(unqs[o]) else unqs[o]) * orf_p_sites[o] for o in grp
        )
        scale = exon_reads / adj if adj > 0 else 0.0
        for o in grp:
            u = 0.0 if np.isnan(unqs[o]) else unqs[o]
            assigned[o] = orf_p_sites[o] * min(1.0, scale * u)
    return assigned


def _connected_orf_groups(orf_ids, features) -> list[list[str]]:
    """Connected components of ORFs linked by a shared feature."""
    adj: dict[str, set[str]] = {o: set() for o in orf_ids}
    for f in features:
        members = [o for o in f["orfs"] if o in adj]
        for a in members:
            adj[a].update(m for m in members if m != a)
    seen: set[str] = set()
    groups: list[list[str]] = []
    for o in orf_ids:
        if o in seen:
            continue
        stack, comp = [o], []
        seen.add(o)
        while stack:
            cur = stack.pop()
            comp.append(cur)
            for nb in adj[cur]:
                if nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
        groups.append(comp)
    return groups
