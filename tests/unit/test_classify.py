"""ORF classification tree vs ORFquant annotate_ORFs ground truth.

The critical test for the lab's uORF/out-of-CDS goal: every (start, stop) case in
the R-dumped grid must get the same category, including the order-sensitive
boundary cases (a true uORF vs overl_uORF, dORF vs overl_dORF).
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from pyorfquant.classify import classify_orf_tx

REF = Path(__file__).parents[1] / "data" / "reference"


def _load_grid():
    p = REF / "ref_classify_tx.tsv"
    if not p.exists():
        pytest.skip("run scripts/dump_orfquant_ref.R to generate classification grid")
    return pd.read_csv(p, sep="\t")


@pytest.mark.groundtruth
def test_classification_grid_matches_orfquant():
    grid = _load_grid()
    for row in grid.itertuples(index=False):
        # ref grid gives ann_sto as stop-EXCLUSIVE; our function takes a
        # stop-INCLUSIVE cds_end and subtracts 3 internally.
        got = classify_orf_tx(row.sta, row.sto, row.ann_sta, row.ann_sto + 3)
        assert got == row.category, (
            f"sta={row.sta} sto={row.sto}: got {got!r}, expected {row.category!r}"
        )


def test_novel_when_no_cds():
    assert classify_orf_tx(10, 50, None, None) == "novel"


def test_uorf_before_overl_uorf():
    # entirely upstream (sto < ann_sta) -> uORF, not overl_uORF
    assert classify_orf_tx(40, 90, 100, 400 + 3) == "uORF"
    # upstream but ends inside CDS -> overl_uORF
    assert classify_orf_tx(40, 250, 100, 400 + 3) == "overl_uORF"


def test_dorf_before_overl_dorf():
    # entirely downstream (sta > ann_sto) -> dORF
    assert classify_orf_tx(430, 460, 100, 400 + 3) == "dORF"
    # starts inside CDS, ends past it -> overl_dORF
    assert classify_orf_tx(250, 460, 100, 400 + 3) == "overl_dORF"


def test_annotated_and_extensions():
    assert classify_orf_tx(100, 400, 100, 400 + 3) == "ORF_annotated"
    assert classify_orf_tx(70, 400, 100, 400 + 3) == "N_extension"
    assert classify_orf_tx(130, 400, 100, 400 + 3) == "N_truncation"
    assert classify_orf_tx(130, 250, 100, 400 + 3) == "nested_ORF"
