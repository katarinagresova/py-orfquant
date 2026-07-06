"""End-to-end ORF calling vs ORFquant on the chr22 *disagreement* fixture.

Where ``test_ground_truth_uorf`` packs genes py-orfquant already reproduces, this
module packs the chr22 genes where py-orfquant and ORFquant *disagreed* on the
whole-genome ``SRR15513199`` TransCODE run, carved by
``scripts/build_diff_fixtures.py`` with ORFquant ground truth from
``scripts/dump_orfquant_diff_ground_truth.R`` (``gt_chr22_diff_orfs.tsv``).

Both tools run on the identical committed carve, which isolates *why* they
disagreed. Two findings drove the fixture down to a minimal, reproducible bug:

* **Most whole-genome disagreements do not reproduce in isolation.** For PPM1F,
  THOC5, ARVCF, DGCR2, RRP7BP, VWFP1, A4GALT, ORFquant's own call *changes* when
  the gene is carved out of the genome (e.g. genome-wide it kept PPM1F's
  annotated start 118, but on the carve it picks start 151 -- exactly
  py-orfquant's call). Those divergences are whole-genome-context effects of
  ORFquant's multi-gene ``select_quantify_ORFs`` deconvolution, not algorithmic
  differences, so they are not testable in a small carve.

* **Two divergences reproduce exactly** -- a genuine, minimal representative
  isoform / parsimony bug. On the carve py-orfquant misses nothing ORFquant
  calls, but calls two *extra* ORFs that ORFquant prunes, because it splits a
  gene's P-sites 50/50 across two equally-supported same-gene isoforms instead
  of collapsing to one representative:

      TBX1    py keeps  ENST00000332710.8_157_1614 (N_truncation) *and*
              ENST00000649276.2_67_1578 (ORF_annotated), 50% each;
              ORFquant keeps only ENST00000649276.2 at 100%.
      UBE2L3  py keeps  ENST00000458578.6_4_639 (ORF_annotated) *and*
              ENST00000342192.9_53_493 (N_truncation), 50% each;
              ORFquant keeps only ENST00000342192.9 at 100%.

The core is already correct here: every ORF ORFquant calls is found, and the
shared ORFs match on category, protein, raw P-sites and p-value. The two
failing tiers -- ``test_no_redundant_isoform_orfs`` / ``test_no_extra_orfs`` and
``test_normalized_quant_matches_on_shared`` -- are the spec for the parsimony
fix in :func:`pyorfquant.quantify.select_quantify_orfs`. They should go green
once that step collapses the redundant same-gene isoform, which also restores
the pruned isoform's shared ORF to 100% of the gene's P-sites.
"""

from __future__ import annotations

import pandas as pd
import pytest

from pyorfquant.pipeline import run_orfquant
from tests.conftest import require_gt

# Genes the fixture was carved to expose (guard against fixture drift).
DIFF_GENES = {
    "PPM1F", "THOC5", "ARVCF", "UBE2L3", "TBX1", "DGCR2", "RRP7BP", "VWFP1",
    "A4GALT",
}

# The exact same-gene isoform ORFs py-orfquant over-calls on the carve: ORFquant's
# parsimony collapses each gene to one representative, py-orfquant keeps both.
REDUNDANT_ISOFORM_OVERCALLS = {
    "ENST00000332710.8_157_1614",  # TBX1  (annotated ENST00000649276.2 is the rep)
    "ENST00000458578.6_4_639",     # UBE2L3 (N_truncation ENST00000342192.9 is the rep)
}


def _strip_stop(s: object) -> str:
    return str(s).strip().rstrip("*").upper()


@pytest.fixture(scope="module")
def called(chr22_diff_annotation, chr22_diff_tracks):
    return run_orfquant(chr22_diff_annotation, tracks=chr22_diff_tracks)


@pytest.fixture(scope="module")
def joined(called):
    """py-orfquant and ground-truth ORF tables plus their id-set relationships."""
    gt = pd.read_csv(require_gt("gt_chr22_diff_orfs.tsv"), sep="\t")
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


# --- fixture guard ----------------------------------------------------------


@pytest.mark.groundtruth
def test_fixture_covers_diff_genes(joined):
    """Guard the fixture: it must still contain the disagreement genes we carved."""
    genes = set(joined["gt"]["gene_name"])
    # A4GALT: ORFquant calls no ORF for it on the carve, so it is absent by design.
    assert (DIFF_GENES - {"A4GALT"}) <= genes, (
        f"fixture lost coverage: missing {(DIFF_GENES - {'A4GALT'}) - genes}"
    )


# --- validated core (should stay green: this half already matches) ----------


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


# --- the reproduced bug: redundant-isoform over-calls (currently RED) --------


@pytest.mark.groundtruth
def test_no_redundant_isoform_orfs(joined):
    """The targeted spec: ORFquant's parsimony prunes the redundant same-gene
    isoform ORF; py-orfquant must too. Names the exact TBX1 / UBE2L3 over-calls.
    """
    leaked = REDUNDANT_ISOFORM_OVERCALLS & joined["only_py"]
    assert not leaked, (
        "py-orfquant kept redundant same-gene isoform ORFs ORFquant prunes: "
        f"{sorted(leaked)}"
    )


@pytest.mark.groundtruth
def test_no_extra_orfs(joined):
    """No false positives at all: select_quantify_ORFs' parsimony must prune them."""
    assert not joined["only_py"], f"py-orfquant extra ORFs: {sorted(joined['only_py'])}"


@pytest.mark.groundtruth
def test_normalized_quant_matches_on_shared(joined):
    """Assigned P_sites / ORF_pct / ORFs_pM match the total_Psites deconvolution.

    Both failure modes trace to the two un-pruned isoform ORFs:
      * ORF_pct: the TBX1 / UBE2L3 representatives read 50% (py splits the gene
        50/50 with the redundant isoform) where ORFquant reads 100%.
      * ORFs_pM: *every* shared ORF reads ~2.3% high, because the two extra ORFs
        inflate py-orfquant's library-size denominator for the pM normalisation.
    Pruning the redundant isoforms fixes both.
    """
    both = joined["both"]
    for oid, r in both.iterrows():
        assert r["p_sites_norm"] == pytest.approx(r["P_sites"], rel=1e-4, abs=1e-6), oid
        assert r["orf_pct_p_sites"] == pytest.approx(
            r["ORF_pct_P_sites"], rel=1e-4, abs=1e-3
        ), oid
        assert r["orfs_pM"] == pytest.approx(r["ORFs_pM"], rel=1e-4, abs=1e-3), oid
