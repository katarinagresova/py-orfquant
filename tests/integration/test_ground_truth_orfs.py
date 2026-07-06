"""End-to-end ORF calling vs ORFquant ground truth (Tier D, full pipeline).

Runs :func:`pyorfquant.pipeline.run_orfquant` on the chr22 fixtures (annotation +
P-site tracks) and compares the called ORFs against ORFquant's
``_final_ORFquant_results`` (``gt_orfs.tsv``): transcript, coordinates, category,
p-value, P-site counts, per-gene percentage and ORFs_pM.
"""

from __future__ import annotations

import pandas as pd
import pytest

from pyorfquant.pipeline import run_orfquant
from tests.conftest import require_gt


@pytest.fixture(scope="module")
def called(chr22_annotation, chr22_tracks):
    return run_orfquant(chr22_annotation, tracks=chr22_tracks)


@pytest.mark.groundtruth
def test_orf_set_matches(called):
    gt = pd.read_csv(require_gt("gt_orfs.tsv"), sep="\t")
    mine = set(
        zip(called.orfs["transcript_id"], called.orfs["start"],
            called.orfs["end"], strict=True)
    )
    exp = set(zip(gt["transcript_id"], gt["start"], gt["end"], strict=True))
    assert mine == exp, f"missing={exp - mine} extra={mine - exp}"


@pytest.mark.groundtruth
def test_orf_fields_match(called):
    gt = pd.read_csv(require_gt("gt_orfs.tsv"), sep="\t").set_index("transcript_id")
    mine = called.orfs.set_index("transcript_id")
    for tx in gt.index:
        g = gt.loc[tx]
        m = mine.loc[tx]
        assert m["category_tx"] == g["ORF_category_Tx"], tx
        assert m["p_sites"] == pytest.approx(g["P_sites_raw"]), tx
        assert m["p_sites_norm"] == pytest.approx(g["P_sites"]), tx
        assert m["orf_pct_p_sites"] == pytest.approx(g["ORF_pct_P_sites"]), tx
        assert m["orfs_pM"] == pytest.approx(g["ORFs_pM"], rel=1e-4), tx
        assert m["pval"] == pytest.approx(g["pval"], rel=1e-4, abs=1e-12), tx


@pytest.mark.groundtruth
def test_orf_proteins_match(called):
    gt = pd.read_csv(require_gt("gt_orfs.tsv"), sep="\t").set_index("transcript_id")
    mine = called.orfs.set_index("transcript_id")
    for tx in gt.index:
        assert mine.loc[tx, "protein"] == gt.loc[tx, "Protein"], tx


@pytest.mark.groundtruth
def test_genomic_blocks_present(called):
    # every called ORF has genome-space blocks whose spans are consistent
    for oid in called.orfs["orf_id"]:
        blocks = called.genomic[oid]
        assert not blocks.empty
        assert (blocks["end"] >= blocks["start"]).all()
