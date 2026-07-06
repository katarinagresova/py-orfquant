"""End-to-end ORF calling vs ORFquant on the richer chr22 uORF/multi-ORF fixture.

The ``test_ground_truth_orfs`` fixture is shallow: five ORFs, one per gene, no
clean out-of-CDS uORF, no overlapping ORFs. This module runs
:func:`pyorfquant.pipeline.run_orfquant` on ``chr22_uorf_region.*`` -- seven
well-expressed chr22 genes from the deeper SRR15513199 sample -- and compares
against ORFquant's own run on the identical fixture
(``gt_chr22_uorf_orfs.tsv``, from ``scripts/dump_orfquant_uorf_ground_truth.R``).
Between them the genes exercise the paths the shallow fixture misses: a uORF
(TCN2), an overlapping dORF (PISD), a nested ORF (TXNRD2), plain dORFs, novel
ORFs, and several multi-ORF-per-gene loci.

ORFs join on id (py ``orf_id`` == ORFquant ``ORF_id_tr``, both
``<tx>_<txStart>_<txEnd>``). Because both tools ran on the same committed
fixture, every tier -- including the library-normalised quantification -- is
directly comparable, exactly as in ``test_ground_truth_orfs``.

All tiers now match: the ORF-level parsimony + deconvolution + iterative
per-ORF-% cutoff of ORFquant's ``select_quantify_ORFs`` is ported in
:func:`pyorfquant.quantify.select_quantify_orfs`, so py-orfquant reproduces the
exact ORF set (no extras, none missed) and the assigned ``P_sites`` /
``ORF_pct_P_sites`` / ``ORFs_pM`` (former OPEN_ISSUES B5b + B3b, now closed).
"""

from __future__ import annotations

import pandas as pd
import pytest

from pyorfquant.pipeline import run_orfquant
from tests.conftest import require_gt

# Categories the shallow chr22_region fixture never exercised end-to-end.
NEW_PATH_CATEGORIES = {"uORF", "overl_dORF", "nested_ORF", "dORF", "novel"}


def _strip_stop(s: object) -> str:
    return str(s).strip().rstrip("*").upper()


@pytest.fixture(scope="module")
def called(chr22_uorf_annotation, chr22_uorf_tracks):
    return run_orfquant(chr22_uorf_annotation, tracks=chr22_uorf_tracks)


@pytest.fixture(scope="module")
def joined(called):
    """py-orfquant and ground-truth ORF tables plus their id-set relationships."""
    gt = pd.read_csv(require_gt("gt_chr22_uorf_orfs.tsv"), sep="\t")
    py = called.orfs.copy()
    py_keys, gt_keys = set(py["orf_id"]), set(gt["ORF_id_tr"])
    both = (
        py.set_index("orf_id")
        .join(gt.set_index("ORF_id_tr"), how="inner", rsuffix="_gt")
    )
    return {
        "py": py,
        "gt": gt,
        "both": both,
        "only_py": py_keys - gt_keys,
        "only_gt": gt_keys - py_keys,
    }


# --- validated core, now on uORF / multi-ORF paths (strict) -----------------


@pytest.mark.groundtruth
def test_fixture_exercises_new_paths(joined):
    """Guard the fixture itself: it must contain the categories we added it for."""
    cats = set(joined["gt"]["ORF_category_Tx"])
    assert NEW_PATH_CATEGORIES <= cats, f"fixture lost coverage: missing {NEW_PATH_CATEGORIES - cats}"


@pytest.mark.groundtruth
def test_all_orfquant_orfs_found(joined):
    """py-orfquant must call every ORF ORFquant called (no false negatives)."""
    assert not joined["only_gt"], f"py-orfquant missed ORFs: {sorted(joined['only_gt'])}"


@pytest.mark.groundtruth
def test_categories_match_on_shared(joined):
    both = joined["both"]
    bad = both[both["category_tx"].astype(str) != both["ORF_category_Tx"].astype(str)]
    assert bad.empty, bad[["category_tx", "ORF_category_Tx"]].to_dict("index")


@pytest.mark.groundtruth
def test_proteins_match_on_shared(joined):
    both = joined["both"]
    bad = both[both["protein"].map(_strip_stop) != both["Protein"].map(_strip_stop)]
    assert bad.empty, sorted(bad.index)


@pytest.mark.groundtruth
def test_raw_psites_match_on_shared(joined):
    both = joined["both"]
    for oid, r in both.iterrows():
        assert r["p_sites"] == pytest.approx(r["P_sites_raw"]), oid


@pytest.mark.groundtruth
def test_pval_matches_on_shared(joined):
    both = joined["both"]
    for oid, r in both.iterrows():
        assert r["pval"] == pytest.approx(r["pval_gt"], rel=1e-4, abs=1e-12), oid


# --- ORF set + normalised quantification (ported select_quantify_ORFs) -------


@pytest.mark.groundtruth
def test_no_extra_orfs(joined):
    """No false positives: select_quantify_ORFs' parsimony + cutoff prune them."""
    assert not joined["only_py"], f"py-orfquant extra ORFs: {sorted(joined['only_py'])}"


@pytest.mark.groundtruth
def test_normalized_quant_matches_on_shared(joined):
    """Assigned P_sites / ORF_pct / ORFs_pM match the total_Psites deconvolution.

    ORFquant rounds ``ORF_pct_P_sites`` to 4 digits, hence the small absolute
    tolerance alongside the relative one.
    """
    both = joined["both"]
    for oid, r in both.iterrows():
        assert r["p_sites_norm"] == pytest.approx(r["P_sites"], rel=1e-4, abs=1e-6), oid
        assert r["orf_pct_p_sites"] == pytest.approx(
            r["ORF_pct_P_sites"], rel=1e-4, abs=1e-3
        ), oid
        assert r["orfs_pM"] == pytest.approx(r["ORFs_pM"], rel=1e-4, abs=1e-3), oid
