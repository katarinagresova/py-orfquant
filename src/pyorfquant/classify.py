"""ORF classification relative to the annotated CDS.

Port of ORFquant's ``annotate_ORFs`` category trees (``orfquant.R`` lines
2782-2800 transcript-space, 2928-2980 genome-space). This is the module the lab
cares about most: it assigns each detected ORF a category (uORF, overl_uORF,
dORF, overl_dORF, nested_ORF, N/C extension/truncation, novel, ...).

Coordinate contract
-------------------
Detected ORFs are **stop-exclusive**; annotated CDS in ``cds_tx_coords`` are
**stop-inclusive**. ORFquant reconciles this with ``ann_stop = cds_end - 3`` in
transcript space (line 2779). We do the same and assert the convention.

The R source uses a **sequential ``if`` cascade where the last true statement
wins** (not ``if/elif``). A naive first-match ``elif`` in R's textual order would
mislabel every out-of-CDS ORF (a true ``uORF`` first matches ``overl_uORF``; a
true ``dORF`` first matches ``overl_dORF``). We reproduce the *intended* semantics
by taking the **last** matching rule, so the labels are correct and match the R
output exactly. See ``docs/OPEN_ISSUES.md`` A1.
"""

from __future__ import annotations

import pandas as pd

# Different-stop rules in ORFquant's textual (line 2791-2798) order.
# Each is (predicate(sta, sto, ann_sta, ann_sto) -> bool, label). The LAST rule
# whose predicate is true wins, reproducing R's overwrite semantics.
_DIFF_STOP_RULES: list[tuple] = [
    (lambda sta, sto, a_sta, a_sto: sta < a_sta and sto < a_sto, "overl_uORF"),
    (lambda sta, sto, a_sta, a_sto: sta < a_sta and sto < a_sta, "uORF"),
    (lambda sta, sto, a_sta, a_sto: sta < a_sta and sto > a_sto, "NC_extension"),
    (lambda sta, sto, a_sta, a_sto: sta > a_sta and sto > a_sto, "overl_dORF"),
    (lambda sta, sto, a_sta, a_sto: sta > a_sto and sto > a_sto, "dORF"),
    (lambda sta, sto, a_sta, a_sto: sta > a_sta and sto < a_sto, "nested_ORF"),
    (lambda sta, sto, a_sta, a_sto: sta == a_sta and sto < a_sto, "C_truncation"),
    (lambda sta, sto, a_sta, a_sto: sta == a_sta and sto > a_sto, "C_extension"),
]


def classify_orf_tx(
    orf_start: int,
    orf_end: int,
    cds_start: int | None,
    cds_end_stop_inclusive: int | None,
) -> str:
    """Classify one ORF against a CDS in transcript space.

    Parameters
    ----------
    orf_start, orf_end : int
        Detected ORF, 1-based transcript coords, **stop-exclusive**.
    cds_start : int | None
        Annotated CDS start in transcript space, or ``None`` if the transcript
        has no annotated CDS (-> ``"novel"``).
    cds_end_stop_inclusive : int | None
        Annotated CDS end in transcript space, **stop-inclusive** (as stored in
        ``cds_tx_coords``). Internally reduced by 3 to compare with the
        stop-exclusive ORF.

    Returns
    -------
    str
        One of the transcript-space ORF categories.
    """
    if cds_start is None or cds_end_stop_inclusive is None:
        return "novel"

    sta, sto = orf_start, orf_end
    a_sta = cds_start
    a_sto = cds_end_stop_inclusive - 3  # stop-inclusive -> stop-exclusive

    if sto == a_sto:  # same stop codon
        if sta == a_sta:
            return "ORF_annotated"
        return "N_extension" if sta < a_sta else "N_truncation"

    # different stop: last matching rule wins (reproduces R overwrite semantics)
    label = "novel"
    for predicate, name in _DIFF_STOP_RULES:
        if predicate(sta, sto, a_sta, a_sto):
            label = name
    return label


def classify_orfs(orfs: pd.DataFrame, annotation) -> pd.DataFrame:
    """Add ``category_tx`` to a detected-ORF table.

    For each ORF, classify it against the annotated CDS of its **own host
    transcript** (``annotation.cds_tx_coords``). ORFs on transcripts without an
    annotated CDS get ``"novel"``.

    Notes
    -----
    ORFquant additionally computes ``ORF_category_Tx_compatible`` against a
    compatible protein-coding transcript (the label used in its FASTA/GTF export).
    Resolving the compatible transcript needs genome-space mapping and is a
    refinement tracked in ``docs/OPEN_ISSUES.md`` (B-series). For a uORF found on
    its own coding transcript's 5'UTR, ``category_tx`` already gives the right
    answer.

    Parameters
    ----------
    orfs : pandas.DataFrame
        Columns must include ``transcript_id``, ``start``, ``end``.
    annotation : Annotation
        Provides ``cds_tx_coords`` (``[transcript_id, start, end]``) and
        ``stop_in_gtf``.

    Returns
    -------
    pandas.DataFrame
        ``orfs`` with an added ``category_tx`` column.
    """
    if not annotation.stop_in_gtf:
        raise ValueError(
            "classify_orfs expects stop-inclusive CDS (annotation.stop_in_gtf); "
            "normalise the annotation first (see OPEN_ISSUES A2)."
        )
    cds = annotation.cds_tx_coords.set_index("transcript_id")
    cds_start = cds["start"].to_dict()
    cds_end = cds["end"].to_dict()

    labels = [
        classify_orf_tx(
            int(row.start),
            int(row.end),
            cds_start.get(row.transcript_id),
            cds_end.get(row.transcript_id),
        )
        for row in orfs.itertuples(index=False)
    ]
    out = orfs.copy()
    out["category_tx"] = labels
    return out
