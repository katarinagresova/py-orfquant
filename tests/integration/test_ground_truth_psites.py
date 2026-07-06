"""P-site pipeline vs ORFquant ground truth (Tier D, P-sites).

Compares :func:`pyorfquant.psites.psites_from_bam` on the chr22 fixture BAM
against ORFquant's ``prepare_for_ORFquant`` output: the all / unique /
unique+mismatch P-site tracks (``gt_P_sites_*.tsv``) and the annotated-junction
counts (``gt_junctions.tsv``).
"""

from __future__ import annotations

import pandas as pd
import pytest

from tests.conftest import require_gt


def _compare_track(mine: pd.DataFrame, gt_path) -> None:
    gt = pd.read_csv(gt_path, sep="\t").astype({"pos": int, "score": int})
    m = mine.astype({"pos": int, "score": int})
    merged = gt.merge(
        m, on=["seqname", "pos", "strand"], how="outer",
        suffixes=("_gt", "_me"), indicator=True,
    )
    assert (merged["_merge"] == "both").all(), "P-site position sets differ"
    assert (merged["score_gt"] == merged["score_me"]).all(), "P-site scores differ"


@pytest.mark.groundtruth
def test_psites_all_match(chr22_tracks):
    _compare_track(chr22_tracks.all, require_gt("gt_P_sites_all.tsv"))


@pytest.mark.groundtruth
def test_psites_unique_match(chr22_tracks):
    _compare_track(chr22_tracks.unique, require_gt("gt_P_sites_uniq.tsv"))


@pytest.mark.groundtruth
def test_psites_unique_mm_match(chr22_tracks):
    _compare_track(chr22_tracks.unique_mm, require_gt("gt_P_sites_uniq_mm.tsv"))


@pytest.mark.groundtruth
def test_psite_totals(chr22_tracks):
    # Guards the read filtering (indels/dups/secondary, offset lookup).
    assert int(chr22_tracks.all["score"].sum()) == 28350
    assert int(chr22_tracks.unique["score"].sum()) == 27212
    assert int(chr22_tracks.unique_mm["score"].sum()) == 1603


@pytest.mark.groundtruth
def test_junctions_match(chr22_tracks):
    gt = pd.read_csv(require_gt("gt_junctions.tsv"), sep="\t")
    mine = chr22_tracks.junctions
    merged = gt.merge(
        mine, on=["seqname", "start", "end", "strand"], how="outer",
        suffixes=("_gt", "_me"), indicator=True,
    )
    assert (merged["_merge"] == "both").all(), "annotated junction sets differ"
    assert (merged["reads_gt"] == merged["reads_me"]).all(), "junction reads differ"
    assert (merged["unique_reads_gt"] == merged["unique_reads_me"]).all()
