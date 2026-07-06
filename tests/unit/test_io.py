"""Output writers: results table, protein FASTA, detected GTF, BED12."""

from __future__ import annotations

import pandas as pd

from pyorfquant.io import (
    write_bed12,
    write_detected_gtf,
    write_protein_fasta,
    write_results_table,
)
from pyorfquant.models import ORFquantResult


def _example_result() -> ORFquantResult:
    orfs = pd.DataFrame({
        "orf_id": ["T1_10_21"],
        "transcript_id": ["T1"],
        "gene_id": ["G1"],
        "gene_name": ["GENE1"],
        "gene_biotype": ["protein_coding"],
        "start": [10], "end": [21],
        "protein": ["MAAA"],
        "category_tx": ["uORF"],
        "p_sites": [30.0], "orfs_pM": [500000.0],
    })
    genomic = {
        "T1_10_21": pd.DataFrame({
            "seqname": ["chrT", "chrT"], "start": [10, 100],
            "end": [15, 105], "strand": ["+", "+"],
        })
    }
    return ORFquantResult(orfs=orfs, genomic=genomic)


def test_write_results_table_tsv(tmp_path):
    out = tmp_path / "orfs.tsv"
    write_results_table(_example_result(), str(out))
    df = pd.read_csv(out, sep="\t")
    assert df.loc[0, "orf_id"] == "T1_10_21"
    assert df.loc[0, "category_tx"] == "uORF"


def test_write_protein_fasta(tmp_path):
    out = tmp_path / "orfs.faa"
    write_protein_fasta(_example_result(), str(out))
    text = out.read_text()
    assert text.startswith(">T1_10_21|protein_coding|G1|")
    assert "MAAA" in text


def test_write_detected_gtf(tmp_path):
    out = tmp_path / "orfs.gtf"
    write_detected_gtf(_example_result(), str(out))
    lines = [ln for ln in out.read_text().splitlines() if ln]
    kinds = [ln.split("\t")[2] for ln in lines]
    assert kinds == ["transcript", "CDS", "CDS"]
    assert all('transcript_id "T1_10_21"' in ln for ln in lines)


def test_write_bed12(tmp_path):
    out = tmp_path / "orfs.bed"
    write_bed12(_example_result(), str(out))
    fields = out.read_text().strip().split("\t")
    assert fields[0] == "chrT"
    assert fields[3] == "T1_10_21"
    assert fields[9] == "2"                 # blockCount
    assert fields[10] == "6,6,"             # blockSizes (both 6 nt)
    assert fields[11] == "0,90,"            # blockStarts (relative)
