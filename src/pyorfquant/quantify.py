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

import math
from itertools import pairwise

import numpy as np
import pandas as pd

from .select import select_parsimony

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
    density = np.divide(p_sites, widths, out=np.full_like(p_sites, np.nan, dtype=float),
                        where=widths > 0)
    total = np.nansum(density)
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
    return _connected_components(orf_ids, (f["orfs"] for f in features))


def _connected_components(orf_ids, membership_sets) -> list[list[str]]:
    """Connected components of ``orf_ids`` linked by shared membership sets."""
    adj: dict[str, set[str]] = {o: set() for o in orf_ids}
    for members in membership_sets:
        ms = [o for o in members if o in adj]
        for a in ms:
            adj[a].update(m for m in ms if m != a)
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


# ---------------------------------------------------------------------------
# select_quantify_ORFs: the ORFquant stage py-orfquant previously skipped.
#
# ORFquant runs this per gene region, AFTER detection + genomically-identical
# collapse and BEFORE classification (``orfquant.R`` 3059). It does two things
# py-orfquant did not:
#   1. an ORF-level parsimony set-cover (same algorithm as ``select_txs``,
#      R 1284-1441) that DROPS ORFs whose feature set is nested in another's;
#   2. the ``unqs``/``unqs_adj`` deconvolution + ``total_Psites`` scaling +
#      iterative ``cutoff_pct`` removal (R 1505-2063) that assigns ``P_sites``
#      and drops ORFs whose within-gene P-site percentage stays below the cutoff.
# Both were tracked as OPEN_ISSUES B5b (the "extra" ORFs) and B3b (normalised
# quantification); they are the same missing function.
# ---------------------------------------------------------------------------


def select_quantify_orfs(
    region_orfs: pd.DataFrame,
    blocks: dict[str, pd.DataFrame],
    cov_all,
    cov_uniq,
    junctions: pd.DataFrame | None,
    *,
    uniq_signal: bool = False,
    cutoff_pct: float = 2.0,
) -> tuple[pd.DataFrame, dict[str, pd.DataFrame]]:
    """Prune + quantify a region's detected ORFs, faithful to ``select_quantify_ORFs``.

    Parameters
    ----------
    region_orfs : pandas.DataFrame
        One row per detected (already identical-collapsed) ORF in a strand-specific
        gene region. Needs ``orf_id``, ``gene_id`` (or ``gene_name``), ``seqname``,
        ``strand`` and ``p_sites`` (``P_sites_raw``).
    blocks : dict[str, pandas.DataFrame]
        ``orf_id -> genome-space exon blocks`` (columns ``start``/``end``).
    cov_all, cov_uniq : GenomeCoverage
        All- and unique-read P-site coverage indexes.
    junctions : pandas.DataFrame | None
        Annotated-junction read table (``PsiteTracks.junctions``).
    uniq_signal : bool
        Use unique-read signal (ORFquant ``uniq_signal``).
    cutoff_pct : float
        Drop ORFs whose within-gene ``ORF_pct_P_sites`` stays below this, iterating
        until stable (ORFquant ``cutoff_pct``, default 2).

    Returns
    -------
    (pandas.DataFrame, dict)
        The surviving ORFs with ``p_sites_norm`` (assigned ``P_sites``) and
        ``orf_pct_p_sites`` attached, plus the ``blocks`` dict restricted to them.
    """
    if region_orfs.empty:
        return region_orfs, blocks

    gene_key = "gene_id" if "gene_id" in region_orfs.columns else "transcript_id"
    gene_of = dict(zip(region_orfs["orf_id"], region_orfs[gene_key], strict=True))
    ps_raw = dict(
        zip(region_orfs["orf_id"], region_orfs["p_sites"].astype(float), strict=True)
    )
    order = list(region_orfs["orf_id"])

    feats = _build_orf_features(region_orfs, blocks, cov_all, cov_uniq, junctions)
    reads_key = "ureads" if uniq_signal else "reads"

    # --- ORF-level parsimony (same set-cover as select_txs) ---
    # ORFquant runs the parsimony over ``c(exbin, junc)`` -- exon bins (genomic
    # order) followed by junctions (per-ORF order), NOT genomically interleaved
    # (orfquant.R 1267, 1287) -- which is the order ``_build_orf_features``
    # returns. That ordering is load-bearing: it places an ORF's 5' *unique*
    # junction AFTER the shared read-bearing exons, so a redundant same-gene
    # isoform accrues an extra internal zero-read feature and loses the tie-break
    # in :func:`select_parsimony` (drops e.g. the TBX1 / UBE2L3 redundant
    # isoforms). ``select_txs`` instead sorts its features (orfquant.R 676),
    # which is why :func:`pyorfquant.select._build_features` sorts but this does
    # not -- the two ORFquant selection passes deliberately differ here.
    rank = {oid: i for i, oid in enumerate(order)}
    parsimony_feats = [
        (f["start"], f["end"], f["orfs"], f[reads_key]) for f in feats
    ]
    kept = select_parsimony(parsimony_feats, rank) if len(order) > 1 else order

    # --- iterative deconvolution + per-ORF-% cutoff ---
    # The deconvolution's group construction uses ``sort(unlist(feats))``
    # (orfquant.R 1784) -- genomically sorted, unlike the parsimony above -- so
    # feed it the sorted view (exon/junction interleaved by position).
    feats_sorted = sorted(
        feats, key=lambda f: (f["start"], f["end"], f["is_junction"])
    )
    for f in feats_sorted:
        f["cov"] = f[reads_key] / f["width"] if f["width"] else 0.0
    final, p_sites, pct = _deconvolve_iterate(
        kept, feats_sorted, gene_of, ps_raw, reads_key, cutoff_pct
    )

    keep_set = set(final)
    out = region_orfs[region_orfs["orf_id"].isin(keep_set)].copy()
    out["p_sites_norm"] = out["orf_id"].map(p_sites).astype(float)
    out["orf_pct_p_sites"] = out["orf_id"].map(pct).astype(float)
    kept_blocks = {o: blocks[o] for o in out["orf_id"] if o in blocks}
    return out, kept_blocks


def _build_orf_features(region_orfs, blocks, cov_all, cov_uniq, junctions):
    """Disjoint exon bins + junctions over the region's ORF genomic structures.

    ORFquant rebuilds a TxDb from the detected ORFs' genomic ranges and takes
    ``disjointExons`` (R 1199-1249); each feature records which ORFs contain it
    and its all/unique P-site reads. Junctions come from the ORFs' introns.
    """
    seqname = region_orfs["seqname"].iloc[0]
    strand = region_orfs["strand"].iloc[0]

    starts, ends, owners = [], [], []
    for oid in region_orfs["orf_id"]:
        b = blocks[oid]
        for s, e in zip(b["start"], b["end"], strict=True):
            starts.append(int(s))
            ends.append(int(e))
            owners.append(oid)
    starts = np.array(starts, dtype=np.int64)
    ends = np.array(ends, dtype=np.int64)
    owners = np.array(owners, dtype=object)

    feats: list[dict] = []
    if len(starts):
        bounds = sorted(set(starts.tolist()) | set((ends + 1).tolist()))
        for lo, hi in pairwise(bounds):
            bs, be = lo, hi - 1
            mask = (starts <= bs) & (ends >= be)
            if not mask.any():
                continue
            members = frozenset(owners[mask].tolist())
            feats.append({
                "start": bs, "end": be, "orfs": members,
                "reads": cov_all.interval_sum(seqname, bs, be, strand),
                "ureads": cov_uniq.interval_sum(seqname, bs, be, strand),
                "is_junction": False, "width": be - bs + 1,
            })

    # junctions = ORF introns; reads from the annotated-junction table
    jmembers: dict[tuple[int, int], set[str]] = {}
    for oid in region_orfs["orf_id"]:
        b = blocks[oid].sort_values("start")
        bs = b["start"].to_numpy()
        be = b["end"].to_numpy()
        for i in range(len(bs) - 1):
            istart, iend = int(be[i]) + 1, int(bs[i + 1]) - 1
            if iend < istart:
                continue
            jmembers.setdefault((istart, iend), set()).add(oid)
    jread: dict[tuple[int, int], tuple[float, float]] = {}
    if junctions is not None and not junctions.empty:
        jt = junctions[(junctions["seqname"] == seqname) & (junctions["strand"] == strand)]
        for r in jt.itertuples(index=False):
            jread[(int(r.start), int(r.end))] = (float(r.reads), float(r.unique_reads))
    for (istart, iend), members in jmembers.items():
        rr, uu = jread.get((istart, iend), (0.0, 0.0))
        feats.append({
            "start": istart, "end": iend, "orfs": frozenset(members),
            "reads": rr, "ureads": uu, "is_junction": True, "width": JUNCTION_COV_LEN,
        })

    # dedup by (range, type) — ORFquant line 1287 — preserving the build order
    # (exon bins genomic-sorted, then junctions in per-ORF unlist order). This is
    # ORFquant's ``c(exbin, junc)`` parsimony feature order; it is NOT globally
    # sorted (select_quantify_orfs sorts separately for the deconvolution).
    seen: set[tuple] = set()
    deduped: list[dict] = []
    for f in feats:
        k = (f["start"], f["end"], f["is_junction"])
        if k in seen:
            continue
        seen.add(k)
        deduped.append(f)
    return deduped


def _deconvolve_iterate(kept, feats, gene_of, ps_raw, reads_key, cutoff_pct):
    """Assign ``P_sites`` and drop sub-cutoff ORFs, iterating until stable.

    Reproduces ORFquant's ``while(length(orf_del)>0)`` loop (R 1505-2063): each
    round restricts feature membership to the surviving ORFs, computes the
    unique-feature ratio (with the ``unqs_adj`` NA/zero imputation fallbacks),
    applies ``total_Psites`` group scaling to get assigned ``P_sites``, then
    removes ORFs whose within-gene percentage is below ``cutoff_pct``.
    """
    current = list(kept)
    p_sites: dict[str, float] = {}
    pct: dict[str, float] = {}
    while current:
        cur_set = set(current)
        sel = [frozenset(o for o in f["orfs"] if o in cur_set) for f in feats]
        unqs = _compute_unqs(current, feats, sel)
        unqs_adj = _impute_unqs(current, feats, sel, unqs)
        unqs_optim = _total_psites_scale(current, feats, sel, unqs_adj, ps_raw, reads_key)
        p_sites = {
            o: (float("nan") if math.isnan(unqs_optim[o]) else ps_raw[o] * unqs_optim[o])
            for o in current
        }
        pct = _per_gene_pct(p_sites, gene_of)
        orf_del = [
            o for o in current if not math.isnan(pct[o]) and pct[o] < cutoff_pct
        ]
        if not orf_del:
            break
        current = [o for o in current if o not in set(orf_del)]
    p_sites = {o: p_sites[o] for o in current}
    pct = {o: pct[o] for o in current}
    return current, p_sites, pct


def _feat_indices(orf, feats, sel):
    return [k for k in range(len(feats)) if orf in sel[k]]


def _compute_unqs(current, feats, sel):
    """Unique-feature ratio per ORF (ORFquant R 1533-1567); NaN if none unique."""
    unqs: dict[str, float] = {}
    for i in current:
        idx = _feat_indices(i, feats, sel)
        if not idx:
            unqs[i] = float("nan")
            continue
        cov_all_i = np.array([feats[k]["cov"] for k in idx])
        uniq_idx = [k for k in idx if len(sel[k]) == 1]
        denom = cov_all_i.mean()
        if uniq_idx and denom:
            num = np.mean([feats[k]["cov"] for k in uniq_idx])
            unqs[i] = min(1.0, float(num / denom))
        else:
            unqs[i] = float("nan")
    return unqs


def _impute_unqs(current, feats, sel, unqs):
    """``unqs_adj`` NA/zero imputation fallbacks (ORFquant R 1569-1778).

    The common path is the iterative block (3): ORFs with no unique feature get a
    residual ratio once their overlapping neighbours are resolved. Blocks (1),
    (2), (4) handle the degenerate all-NA / all-zero / leftover-NA cases; block
    (5) falls back to an even ``1/n`` split when nothing is positive.
    """
    unqs_adj = dict(unqs)

    def nas():
        return [o for o in current if math.isnan(unqs_adj[o])]

    def okk():
        return {o: unqs_adj[o] for o in current if not math.isnan(unqs_adj[o])}

    # (1) all NA
    if not okk():
        na = nas()
        unqs_adj.update(_impute_even(na, set(na), unqs_adj, feats, sel))

    # (2) all resolved values are zero
    ok = okk()
    if ok and len(ok) == len(current) and all(v == 0 for v in ok.values()):
        zero = list(ok)
        unqs_adj.update(_impute_even(zero, set(zero), ok, feats, sel))

    # (3) iterative: resolve NAs against already-resolved neighbours
    na = nas()
    if na and okk():
        while True:
            prev = len(na)
            unqs_adj.update(_impute_iterative(na, okk(), feats, sel))
            na = nas()
            if len(na) >= prev:
                break
        # (4) still NA
        na = nas()
        if na:
            unqs_adj.update(_impute_even(na, set(na), unqs_adj, feats, sel))

    # (5) nothing positive -> even split
    if current and not any(
        (not math.isnan(unqs_adj[o])) and unqs_adj[o] > 0 for o in current
    ):
        n = len(current)
        for o in current:
            unqs_adj[o] = 1.0 / n
    return unqs_adj


def _impute_even(na_names, na_set, ref_vals, feats, sel):
    """Distribute shared coverage across co-unresolved ORFs (R blocks 1/2/4)."""
    out: dict[str, float] = {}
    for i in na_names:
        idx = _feat_indices(i, feats, sel)
        cov_feat = np.array([feats[k]["cov"] for k in idx])
        cov_adj = cov_feat.copy()
        for jj, k in enumerate(idx):
            members = list(sel[k])
            nass = [t for t in members if t in na_set]
            nonna = [t for t in members if t not in na_set]
            share = sum(ref_vals.get(t, 0.0) for t in nonna)
            adj = cov_feat[jj] - cov_feat[jj] * share
            if len(nass) > 1:
                adj = (cov_feat[jj] - cov_feat[jj] * share) / len(nass)
            if not nonna:
                adj = cov_feat[jj] / len(nass) if nass else 0.0
            cov_adj[jj] = max(adj, 0.0)
        denom = cov_feat.mean() if len(cov_feat) else 0.0
        unq = cov_adj.mean() / denom if denom else float("nan")
        out[i] = min(unq, 1.0) if not math.isnan(unq) else unq
    return out


def _impute_iterative(na_names, unqs_okk, feats, sel):
    """One pass of ORFquant's block (3): residual ratio after removing resolved ORFs."""
    out: dict[str, float] = {}
    for i in na_names:
        idx = _feat_indices(i, feats, sel)
        cov_feat = np.array([feats[k]["cov"] for k in idx])
        adj_cov = cov_feat.copy()
        uniq_mask = []
        for jj, k in enumerate(idx):
            members = list(sel[k])
            resolved = [unqs_okk[t] for t in members if t in unqs_okk]
            unresolved = [t for t in members if t not in unqs_okk]
            uniq_mask.append(len(unresolved) == 1)
            adj = cov_feat[jj]
            vals = [v for v in resolved if not math.isnan(v)]
            if vals:
                adj = max(adj - adj * sum(vals), 0.0)
            adj_cov[jj] = adj
        if any(uniq_mask):
            m = adj_cov.mean()
            if m == 0:
                out[i] = 0.0
            else:
                out[i] = min(1.0, float(adj_cov[np.array(uniq_mask)].mean() / m))
        else:
            out[i] = float("nan")
    return out


def _total_psites_scale(current, feats, sel, unqs_adj, ps_raw, reads_key):
    """``total_Psites`` group scaling -> per-ORF scale in [0, 1] (R 1887-1962)."""
    groups = _orfquant_groups(sel)
    adj_psts = {
        o: (0.0 if math.isnan(unqs_adj[o]) else unqs_adj[o]) * ps_raw[o]
        for o in current
    }
    # ORFquant inits final_scls to unqs_tott (unqs_adj), then overwrites per group.
    final_scls = dict(unqs_adj)
    for grp in groups:
        exon_reads = sum(
            feats[k][reads_key]
            for k in range(len(feats))
            if not feats[k]["is_junction"] and (sel[k] & grp)
        )
        denom = sum(adj_psts[o] for o in grp if o in adj_psts)
        scale = exon_reads / denom if denom > 0 else 0.0  # 1/0 -> Inf -> 0
        for o in grp:
            if o in final_scls:
                final_scls[o] = scale
    unqs_optim: dict[str, float] = {}
    for o in current:
        if math.isnan(unqs_adj[o]):
            unqs_optim[o] = float("nan")
        else:
            unqs_optim[o] = min(1.0, final_scls[o] * unqs_adj[o])
    return unqs_optim


def _orfquant_groups(sel) -> list[set[str]]:
    """ORFquant's ``orfgrps`` construction over features (R 1890-1919).

    Deliberately NOT connected components: ORFquant iterates features in genomic
    order and, when a feature's members are *all* new (none yet grouped), appends
    each as a *separate singleton*; the merge step (``which(orfgrps %in% fezzo)``)
    then only matches singleton groups because R coerces multi-element list
    entries to un-matchable strings. So ORFs that first co-occur in an all-new
    feature stay in separate groups unless a later feature re-links a singleton.
    This quirk is load-bearing: it isolates e.g. a uORF that shares only its
    (all-new) first exon with the host CDS, letting its ``total_Psites`` scale
    reach 1. ``sel`` is the per-feature selected membership, in featsall order.
    """
    orfgrps: list[set[str]] = []
    for members in sel:
        fezzo = set(members)
        if not fezzo:
            continue
        grouped: set[str] = set().union(*orfgrps) if orfgrps else set()
        if not (fezzo & grouped):
            orfgrps.extend({m} for m in fezzo)  # all-new -> separate singletons
        else:
            hit = [
                i for i, grp in enumerate(orfgrps)
                if len(grp) == 1 and next(iter(grp)) in fezzo
            ]
            for i in hit:
                orfgrps[i] = orfgrps[i] | fezzo
    # unique, then drop groups fully contained in another (R 1904-1919)
    uniq: list[set[str]] = []
    for g in orfgrps:
        if g not in uniq:
            uniq.append(g)
    keep: list[set[str]] = []
    for i, g in enumerate(uniq):
        if any(i != j and g <= h for j, h in enumerate(uniq)):
            continue
        keep.append(g)
    return keep


def _per_gene_pct(p_sites, gene_of):
    """Per-gene ``ORF_pct_P_sites`` (R 1996-2000); NaN P_sites -> NaN, sum 0 -> 0."""
    by_gene: dict[str, list[str]] = {}
    for o in p_sites:
        by_gene.setdefault(gene_of[o], []).append(o)
    pct: dict[str, float] = {}
    for orfs in by_gene.values():
        total = sum(p_sites[o] for o in orfs if not math.isnan(p_sites[o]))
        for o in orfs:
            if math.isnan(p_sites[o]):
                pct[o] = float("nan")
            elif total > 0:
                pct[o] = p_sites[o] * 100.0 / total
            else:
                pct[o] = 0.0
    return pct
