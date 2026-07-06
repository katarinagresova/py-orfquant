"""Integration tests on a small synthetic genome.

Builds an indexed FASTA + GTF with:
- T1: single-exon (+) transcript with a uORF in its 5'UTR and an annotated CDS,
- T2: two-exon (-) transcript with an annotated CDS (exercises splice-aware
  annotation + minus strand),
then tests load_annotation and the end-to-end detect_and_classify (which must find
and correctly label the uORF).
"""

from __future__ import annotations

import numpy as np
import pysam
import pytest

from pyorfquant.annotation import load_annotation, transcript_sequence
from pyorfquant.pipeline import detect_and_classify
from pyorfquant.sequence import Genome, revcomp

CHROM = "chrT"
CHROM_LEN = 1000

# ---- T1 (+ strand, single exon at chrT:1-300) --------------------------------
# 5'UTR (1-60) with a uORF (ATG at 10, TAA at 22-24 -> ORF 10-21);
# CDS (61-300): ATG + 78x GCT + TAA (240 nt, stop-inclusive).
_T1_UTR = "CACACACAC" + "ATGGCTGCTGCTTAA" + "CAC" * 12  # len 9+15+36 = 60
_T1_CDS = "ATG" + "GCT" * 78 + "TAA"                     # len 240
T1_SEQ = _T1_UTR + _T1_CDS                               # len 300
assert len(T1_SEQ) == 300

# ---- T2 (- strand, two exons: chrT:500-539 and chrT:400-449) -----------------
# Transcript (5'->3') sequence: exon order is high-genomic-coord first on '-'.
_T2_SEQ = "GG" + "ATG" + "GCT" * 24 + "TAA" + "GGGGG"    # 2+3+72+3+5 = 85
# split into exon-sized chunks in tx order: exon1 (500-539)=40nt, exon2 (400-449)=45nt
assert len(_T2_SEQ) == 85
_T2_EXON1_TX = _T2_SEQ[:40]
_T2_EXON2_TX = _T2_SEQ[40:]


def _build(tmp_path):
    # assemble the plus-strand genomic sequence
    genome = ["A"] * CHROM_LEN
    # T1 plus strand: place directly at 1-300 (0-based 0..299)
    for i, base in enumerate(T1_SEQ):
        genome[i] = base
    # T2 minus strand: genomic (+strand) sequence is revcomp of each tx exon chunk
    # exon1 at 500-539 (0-based 499..538); exon2 at 400-449 (0-based 399..443)... use 45nt
    e1 = revcomp(_T2_EXON1_TX)  # 40 nt -> genomic 500-539
    e2 = revcomp(_T2_EXON2_TX)  # 45 nt -> genomic 400-444
    for i, base in enumerate(e1):
        genome[500 - 1 + i] = base
    for i, base in enumerate(e2):
        genome[400 - 1 + i] = base
    fasta = tmp_path / "synth.fa"
    fasta.write_text(f">{CHROM}\n{''.join(genome)}\n")
    pysam.faidx(str(fasta))

    # GTF: T1 CDS 61-300; T2 exons 500-539 & 400-449(->444), CDS across both
    gtf = tmp_path / "synth.gtf"
    lines = [
        # T1
        f'{CHROM}\tsy\texon\t1\t300\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1"; gene_type "protein_coding"; transcript_type "protein_coding";',
        f'{CHROM}\tsy\tCDS\t61\t300\t.\t+\t0\tgene_id "G1"; transcript_id "T1"; gene_name "GENE1"; gene_type "protein_coding"; transcript_type "protein_coding";',
        # T2 (- strand), two exons
        f'{CHROM}\tsy\texon\t500\t539\t.\t-\t.\tgene_id "G2"; transcript_id "T2"; gene_name "GENE2"; gene_type "protein_coding"; transcript_type "protein_coding";',
        f'{CHROM}\tsy\texon\t400\t444\t.\t-\t.\tgene_id "G2"; transcript_id "T2"; gene_name "GENE2"; gene_type "protein_coding"; transcript_type "protein_coding";',
        # CDS = tx positions 3..80 (ATG at tx3, TAA at tx78-80), width 78.
        # exon1 (5'=539, minus): tx3->537 .. tx40->500  => genomic 500-537
        # exon2 (5'=444, minus): tx41->444 .. tx80->405 => genomic 405-444
        f'{CHROM}\tsy\tCDS\t500\t537\t.\t-\t0\tgene_id "G2"; transcript_id "T2"; gene_name "GENE2"; gene_type "protein_coding"; transcript_type "protein_coding";',
        f'{CHROM}\tsy\tCDS\t405\t444\t.\t-\t0\tgene_id "G2"; transcript_id "T2"; gene_name "GENE2"; gene_type "protein_coding"; transcript_type "protein_coding";',
    ]
    gtf.write_text("\n".join(lines) + "\n")
    return str(gtf), str(fasta)


@pytest.fixture
def synth(tmp_path):
    return _build(tmp_path)


def test_load_annotation_basic(synth):
    gtf, fasta = synth
    anno = load_annotation(gtf, fasta)
    assert set(anno.transcript_ids()) == {"T1", "T2"}
    assert anno.stop_in_gtf is True
    # T1 CDS in transcript space: start 61, end 300 (stop-inclusive), width 240
    t1 = anno.cds_tx_coords.set_index("transcript_id").loc["T1"]
    assert (int(t1.start), int(t1.end), int(t1.width)) == (61, 300, 240)


def test_transcript_sequence_plus(synth):
    gtf, fasta = synth
    anno = load_annotation(gtf, fasta)
    with Genome(fasta) as g:
        assert transcript_sequence(anno, "T1", g) == T1_SEQ


def test_transcript_sequence_minus_spliced(synth):
    gtf, fasta = synth
    anno = load_annotation(gtf, fasta)
    with Genome(fasta) as g:
        # minus-strand spliced sequence must equal the designed transcript
        assert transcript_sequence(anno, "T2", g) == _T2_SEQ


def test_minus_strand_cds_tx_coords(synth):
    gtf, fasta = synth
    anno = load_annotation(gtf, fasta)
    t2 = anno.cds_tx_coords.set_index("transcript_id").loc["T2"]
    # CDS designed at tx 3..80 -> width 78 (multiple of 3)
    assert int(t2.width) % 3 == 0
    assert int(t2.start) < int(t2.end)


def test_detect_and_classify_finds_uorf(synth):
    gtf, fasta = synth
    anno = load_annotation(gtf, fasta)
    # transcript-space periodic coverage: frame-0 signal (1-based pos % 3 == 1)
    cov = np.zeros(300)
    for pos in range(1, 301):
        if pos % 3 == 1:
            cov[pos - 1] = 5.0
    result = detect_and_classify(anno, {"T1": cov})
    cats = dict(zip(result.orfs["orf_id"], result.orfs["category_tx"], strict=True))
    # the uORF (10-21) must be found and labelled uORF
    assert "T1_10_21" in cats, cats
    assert cats["T1_10_21"] == "uORF"
    # the annotated CDS ORF (61-297) must be labelled ORF_annotated
    assert cats.get("T1_61_297") == "ORF_annotated", cats
