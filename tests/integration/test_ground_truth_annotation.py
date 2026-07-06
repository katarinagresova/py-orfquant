"""Annotation loading vs ORFquant ground truth (Tier C).

Compares :func:`pyorfquant.load_annotation` on the real chr22 GENCODE v47 region
against ORFquant's ``prepare_annotation_files`` output (``gt_cds_txs_coords.tsv``,
``gt_start_stop_codons.tsv``, ``gt_stop_in_gtf.txt``).
"""

from __future__ import annotations

import pandas as pd
import pytest

from tests.conftest import require_gt


@pytest.mark.groundtruth
def test_stop_in_gtf(chr22_annotation):
    expected = require_gt("gt_stop_in_gtf.txt").read_text().strip()
    # ORFquant stores "*" when the annotated CDS includes the stop codon.
    assert chr22_annotation.stop_in_gtf == (expected == "*")


@pytest.mark.groundtruth
def test_cds_tx_coords_match(chr22_annotation):
    gt = pd.read_csv(require_gt("gt_cds_txs_coords.tsv"), sep="\t")
    mine = chr22_annotation.cds_tx_coords.set_index("transcript_id")
    gt = gt.set_index("transcript_id")
    assert set(gt.index) == set(mine.index), "coding transcript set differs"
    joined = gt.join(mine[["start", "end", "width"]], rsuffix="_me")
    assert (joined["start"] == joined["start_me"]).all()
    assert (joined["end"] == joined["end_me"]).all()
    assert (joined["width"] == joined["width_me"]).all()


@pytest.mark.groundtruth
def test_start_stop_codon_positions_match(chr22_annotation):
    """Start/stop codon first-nt genomic positions match ORFquant.

    ORFquant records, per gene, a genomic single-nt position for each start and
    stop codon. We derive the same from the CDS: start = first CDS nt, stop =
    first nt of the stop codon (CDS end includes the stop, so stop-first-nt =
    cds_end - 2 on ``+`` / cds_start + 2 on ``-``).
    """
    gt = pd.read_csv(require_gt("gt_start_stop_codons.tsv"), sep="\t")
    gt_starts = set(
        gt.loc[gt["type"].str.contains("start_codon"), ["seqname", "pos", "strand"]]
        .itertuples(index=False, name=None)
    )
    gt_stops = set(
        gt.loc[gt["type"].str.contains("stop_codon"), ["seqname", "pos", "strand"]]
        .itertuples(index=False, name=None)
    )

    cds = chr22_annotation.cds
    my_starts: set[tuple] = set()
    my_stops: set[tuple] = set()
    for _tx, g in cds.groupby("transcript_id", sort=False):
        strand = g["strand"].iloc[0]
        seqname = g["seqname"].iloc[0]
        lo, hi = int(g["start"].min()), int(g["end"].max())
        if strand == "+":
            my_starts.add((seqname, lo, strand))
            my_stops.add((seqname, hi - 2, strand))
        else:
            my_starts.add((seqname, hi, strand))
            my_stops.add((seqname, lo + 2, strand))

    # ORFquant collapses to unique codon positions per gene; every position it
    # reports must be produced by our CDS, and vice versa.
    assert my_starts == gt_starts
    assert my_stops == gt_stops
