"""Representative-transcript selection per gene locus.

Port of ORFquant's ``select_txs`` (``orfquant.R`` 636-878). Per reduced gene
region, ORFquant does NOT test every isoform; it picks a parsimonious set of
representative transcripts whose P-site *features* (disjoint exon bins +
annotated junctions) explain the observed signal. Without this, every isoform
of an expressed gene yields a near-duplicate ORF (43 vs the 5 ORFquant reports
on the chr22 fixture).

The algorithm, faithful to the R:

1. Features over the region = disjoint exon bins (of the region's transcripts) +
   annotated junctions. Each feature carries its transcript membership and a
   P-site read count (``reads`` for all, ``unique_reads`` for unique).
2. Skip the region if total feature reads < 4 (matches the >4 region gate).
3. With a single transcript, keep it.
4. Nested removal: drop a transcript whose feature set is a strict subset of
   another's (keep the more complete isoform); identical pairs keep the first.
5. One greedy covering pass: keep transcripts that explain a not-yet-explained
   read-bearing ("good") feature, and among transcripts explaining the same good
   features prefer the one spanning fewer internal zero-read ("bad") features.

``while(change>0)`` in the R runs exactly once (``change`` is always 0), so the
covering pass is single, not iterated.
"""

from __future__ import annotations

from itertools import pairwise

import numpy as np

from .psites import GenomeCoverage


def _annotation_order(annotation) -> dict[str, int]:
    """Transcript -> first-appearance index in the annotation (GTF order).

    Prefers the precomputed ``annotation.tx_order`` (built once in
    ``load_annotation``); falls back to scanning ``exons`` for hand-built
    annotations without the index.
    """
    order = getattr(annotation, "tx_order", None)
    if order:
        return order
    tx = annotation.exons["transcript_id"]
    return {t: i for i, t in enumerate(dict.fromkeys(tx.tolist()))}


def reduce_gene_regions(annotation) -> list[tuple[str, int, int, str]]:
    """Merged transcript spans (strand-specific) — ORFquant's ``genes_red``.

    Returns ``(seqname, start, end, strand)`` for each connected locus.
    """
    ex = annotation.exons
    spans = (
        ex.groupby(["transcript_id", "seqname", "strand"])
        .agg(start=("start", "min"), end=("end", "max"))
        .reset_index()
    )
    regions: list[tuple[str, int, int, str]] = []
    for (seqname, strand), g in spans.groupby(["seqname", "strand"], sort=False):
        iv = sorted(zip(g["start"], g["end"], strict=True))
        cur_s, cur_e = iv[0]
        for s, e in iv[1:]:
            if s <= cur_e + 1:
                cur_e = max(cur_e, e)
            else:
                regions.append((seqname, cur_s, cur_e, strand))
                cur_s, cur_e = s, e
        regions.append((seqname, cur_s, cur_e, strand))
    return regions


def _region_exons(annotation, region):
    """Exons overlapping ``region`` as ``(starts, ends, txs)`` numpy arrays.

    Slices the precomputed per-``(seqname, strand)`` start-sorted arrays: only
    exons with ``start <= r_end`` (a prefix, bounded by ``searchsorted``) can
    overlap, then the exact ``end >= r_start`` predicate is applied — identical
    to the old full-table ``(end >= r_start) & (start <= r_end)`` mask, but over
    the chromosome slice rather than all ~3M rows. Falls back to a scan for
    hand-built annotations without the index.
    """
    seqname, r_start, r_end, strand = region
    idx = getattr(annotation, "exons_by_seq_strand", None)
    if idx is not None:
        arrays = idx.get((seqname, strand))
        if arrays is None:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty, np.empty(0, dtype=object)
        starts, ends, txs = arrays
        hi = int(np.searchsorted(starts, r_end, side="right"))
        s, e, t = starts[:hi], ends[:hi], txs[:hi]
        mask = e >= r_start
        return s[mask], e[mask], t[mask]
    ex = annotation.exons
    reg_ex = ex[
        (ex["seqname"] == seqname)
        & (ex["strand"] == strand)
        & (ex["end"] >= r_start)
        & (ex["start"] <= r_end)
    ]
    return (
        reg_ex["start"].to_numpy(),
        reg_ex["end"].to_numpy(),
        reg_ex["transcript_id"].to_numpy(),
    )


def _exon_bins(
    starts: np.ndarray, ends: np.ndarray, txs: np.ndarray
) -> list[tuple[int, int, frozenset[str]]]:
    """Disjoint exonic parts of a set of exons with transcript membership.

    Equivalent to ``disjointExons`` over the region: partition the covered
    genomic space at every exon boundary; each part records the transcripts
    whose exons contain it. Parts with no transcript are dropped.
    """
    if len(starts) == 0:
        return []
    bounds = sorted(set(starts.tolist()) | set((ends + 1).tolist()))
    bins: list[tuple[int, int, frozenset[str]]] = []
    for lo, hi in pairwise(bounds):
        b_start, b_end = lo, hi - 1
        mask = (starts <= b_start) & (ends >= b_end)
        if not mask.any():
            continue
        members = frozenset(txs[mask].tolist())
        bins.append((b_start, b_end, members))
    return bins


def _junction_members(
    annotation, region, region_txs
) -> dict[tuple[int, int], frozenset[str]]:
    """Transcript membership of each annotated intron overlapping the region.

    Only the region's transcripts (``region_txs``) can contribute a
    region-overlapping intron — every exon of a region transcript lies within
    the region span — so iterating them (via ``exon_blocks_by_tx``) instead of
    every transcript on the chromosome yields the identical membership.
    """
    _seqname, r_start, r_end, _strand = region
    blocks_by_tx = getattr(annotation, "exon_blocks_by_tx", None)
    members: dict[tuple[int, int], set[str]] = {}
    for tx in region_txs:
        blocks = blocks_by_tx.get(tx) if blocks_by_tx is not None else None
        if blocks is not None:
            arr = np.array(blocks, dtype=np.int64)
            s = np.sort(arr[:, 0])
            e = np.sort(arr[:, 1])
        else:
            g = annotation.exons[annotation.exons["transcript_id"] == tx]
            s = np.sort(g["start"].to_numpy())
            e = np.sort(g["end"].to_numpy())
        for i in range(len(s) - 1):
            istart, iend = e[i] + 1, s[i + 1] - 1
            if iend < istart or iend < r_start or istart > r_end:
                continue
            members.setdefault((int(istart), int(iend)), set()).add(tx)
    return {k: frozenset(v) for k, v in members.items()}


def _build_features(annotation, region, tracks, uniq_signal: bool):
    """Region features (exon bins + junctions) with membership and read counts.

    Returns a list of ``(start, end, txs, reads)`` sorted by ``start``, where
    ``reads`` is the P-site count used for selection (all or unique).
    """
    seqname, _r_start, _r_end, strand = region
    starts, ends, txs = _region_exons(annotation, region)
    cov = GenomeCoverage(tracks.unique if uniq_signal else tracks.all)

    feats: list[tuple[int, int, frozenset[str], float]] = []
    for b_start, b_end, members in _exon_bins(starts, ends, txs):
        reads = cov.interval_sum(seqname, b_start, b_end, strand)
        feats.append((b_start, b_end, members, reads))

    # junctions: reads from the matched junction table
    region_txs = list(dict.fromkeys(txs.tolist()))
    jmembers = _junction_members(annotation, region, region_txs)
    if tracks.junctions is not None and not tracks.junctions.empty:
        jt = tracks.junctions
        jt = jt[(jt["seqname"] == seqname) & (jt["strand"] == strand)]
        col = "unique_reads" if uniq_signal else "reads"
        jread = {
            (int(r.start), int(r.end)): float(getattr(r, col))
            for r in jt.itertuples(index=False)
        }
    else:
        jread = {}
    for (istart, iend), members in jmembers.items():
        feats.append((istart, iend, members, jread.get((istart, iend), 0.0)))

    feats.sort(key=lambda f: (f[0], f[1]))
    return feats


def select_txs(annotation, region, tracks, uniq_signal: bool = False) -> list[str]:
    """Representative transcripts for a region (``[]`` if it fails the read gate)."""
    feats = _build_features(annotation, region, tracks, uniq_signal)
    if not feats:
        return []
    d = np.array([f[3] for f in feats], dtype=float)
    if d.sum() < 4:
        return []
    return select_parsimony(feats, _annotation_order(annotation))


def select_parsimony(
    feats: list[tuple[int, int, frozenset[str], float]],
    rank: dict[str, int],
) -> list[str]:
    """ORFquant's parsimonious set-cover over features (``orfquant.R`` 1284-1441).

    Shared by :func:`select_txs` (features = transcript exon bins + junctions,
    entities = transcripts) and :func:`pyorfquant.quantify.select_quantify_orfs`
    (features = ORF genomic exon bins + junctions, entities = ORFs) -- ORFquant
    itself notes the ORF selection "uses the same method as the ``select_txs``
    function". ``feats`` is ``(start, end, members, reads)`` sorted by genomic
    position; ``rank`` orders entities for the (stable) tie-breaks (GTF order for
    transcripts, detection order for ORFs). Returns the kept entities in
    first-appearance order.
    """
    # entities in order of first appearance across (genomic-sorted) features;
    # within a feature, order by ``rank`` (GTF appearance for transcripts,
    # detection order for ORFs), matching ORFquant's TxDb-ordered name lists.
    txs_order: list[str] = []
    seen: set[str] = set()
    for _, _, members, _ in feats:
        for tx in sorted(members, key=lambda t: rank.get(t, 1 << 30)):
            if tx not in seen:
                seen.add(tx)
                txs_order.append(tx)
    if len(txs_order) < 2:
        return txs_order

    d = np.array([f[3] for f in feats], dtype=float)

    # feature membership sets per transcript (by feature index)
    def feats_of(tx: str) -> set[int]:
        return {i for i, f in enumerate(feats) if tx in f[2]}

    yes_by_tx = {tx: feats_of(tx) for tx in txs_order}
    n_feats = len(feats)

    # --- nested removal ---
    nest: set[str] = set()
    ident_first: set[str] = set()
    for tx in txs_order:
        yes = yes_by_tx[tx]
        nested = False
        for other in txs_order:
            if other == tx:
                continue
            yesj = yes_by_tx[other]
            if yes == yesj:
                ident_first.add(sorted([tx, other])[0])
            # tx's features subset of other's, and there are more features overall
            if yes <= yesj and n_feats > len(yes):
                nested = True
        if nested:
            nest.add(tx)
    nest -= ident_first
    txs_sofar = [tx for tx in txs_order if tx not in nest]

    # --- single greedy covering pass ---
    good = {i for i in range(n_feats) if d[i] > 0}
    bad = {i for i in range(n_feats) if d[i] == 0}

    txs_good: list[str] = []
    expl_good: set[int] = set()

    def ordered_feats(tx: str) -> list[int]:
        return [i for i in range(n_feats) if tx in feats[i][2]]

    for tx in txs_sofar:
        expl_old = set(expl_good)
        tx_feats = ordered_feats(tx)
        tx_good = [i for i in tx_feats if i in good]
        tx_bad = [i for i in tx_feats if i in bad]
        if not tx_good:
            continue
        explains_new = any(i not in expl_old for i in tx_good)
        if explains_new:
            to_rem = []
            for j in [t for t in txs_good]:
                j_feats = ordered_feats(j)
                j_good = [i for i in j_feats if i in good]
                if set(j_good) <= set(tx_good):
                    to_rem.append(j)
                if to_rem:
                    txs_good = [t for t in txs_good if t not in to_rem]
            if tx not in txs_good:
                txs_good.append(tx)
            expl_good.update(tx_good)
        else:
            to_rem = []
            moref = []
            tx_good_set = set(tx_good)
            for j in [t for t in txs_good]:
                j_feats = ordered_feats(j)
                j_good = [i for i in j_feats if i in good]
                j_bad = [i for i in j_feats if i in bad]
                moref.append(any(i not in set(j_good) for i in tx_good))
                if set(j_good) <= tx_good_set:
                    if len(tx_good) > len(j_good):
                        to_rem.append(j)
                    elif len(tx_good) == len(j_good) and tx_good:
                        int_bad = _internal_bad(tx_feats, tx_good, tx_bad)
                        cint_bad = _internal_bad(j_feats, j_good, j_bad)
                        if int_bad <= cint_bad:
                            if tx not in txs_good:
                                txs_good.append(tx)
                            expl_good.update(tx_good)
                            if int_bad < cint_bad:
                                to_rem.append(j)
            if to_rem:
                txs_good = [t for t in txs_good if t not in to_rem]
                if tx not in txs_good:
                    txs_good.append(tx)
                expl_good.update(tx_good)
            elif moref and all(moref):
                if tx not in txs_good:
                    txs_good.append(tx)
                expl_good.update(tx_good)

    # Return in txs_sels order (feature-first-appearance) so the downstream
    # compatible-ORF collapse keeps the same representative ORFquant does
    # (ORFquant: txs_sels = unique(unlist(txs_selected))).
    good = set(txs_good)
    return [tx for tx in txs_order if tx in good]


def _internal_bad(tx_feats: list[int], tx_good: list[int], tx_bad: list[int]) -> int:
    """Count zero-read features between a transcript's first and last good feature.

    ``tx_feats`` are the transcript's feature indices in genomic order.
    """
    fi = tx_feats.index(tx_good[0])
    la = tx_feats.index(tx_good[-1])
    span = set(tx_feats[fi : la + 1])
    return len([i for i in tx_bad if i in span])
