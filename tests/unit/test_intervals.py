"""Splice-aware transcript<->genome coordinate mapping."""

from __future__ import annotations

from pyorfquant.intervals import (
    cds_tx_coords,
    genome_pos_to_tx,
    transcript_length,
    tx_interval_to_genome,
)

# Plus-strand transcript: exons 100-119 and 200-219 (each width 20), tx len 40.
PLUS_EXONS = [(100, 119), (200, 219)]
# Minus-strand transcript, same genomic exons but tx order is descending.
MINUS_EXONS = [(200, 219), (100, 119)]


def test_transcript_length():
    assert transcript_length(PLUS_EXONS) == 40


def test_genome_to_tx_plus():
    assert genome_pos_to_tx(100, PLUS_EXONS, "+") == 1
    assert genome_pos_to_tx(119, PLUS_EXONS, "+") == 20
    assert genome_pos_to_tx(200, PLUS_EXONS, "+") == 21
    assert genome_pos_to_tx(150, PLUS_EXONS, "+") is None  # intron


def test_genome_to_tx_minus():
    # 5' end of a minus transcript is the highest genomic coord (219)
    assert genome_pos_to_tx(219, MINUS_EXONS, "-") == 1
    assert genome_pos_to_tx(200, MINUS_EXONS, "-") == 20
    assert genome_pos_to_tx(119, MINUS_EXONS, "-") == 21


def test_tx_interval_to_genome_within_exon():
    assert tx_interval_to_genome(1, 10, PLUS_EXONS, "+") == [(100, 109)]


def test_tx_interval_spanning_junction_plus():
    # tx 15..25 spans the junction (exon1 tail 114-119, exon2 head 200-204)
    blocks = tx_interval_to_genome(15, 25, PLUS_EXONS, "+")
    assert blocks == [(114, 119), (200, 204)]


def test_tx_interval_spanning_junction_minus():
    # minus strand: tx 15..25 -> exon1 (200-219) tail + exon2 (100-119) head
    blocks = tx_interval_to_genome(15, 25, MINUS_EXONS, "-")
    # tx pos 15..20 in first exon (200-219, 5'=219): 219-14=205 .. 219-19=200
    # tx pos 21..25 in second exon (100-119, 5'=119): 119-0=119 .. 119-4=115
    assert blocks == [(115, 119), (200, 205)]


def test_cds_tx_coords_plus():
    # CDS = genomic 110-119 + 200-209 -> tx 11..30
    cds = [(110, 119), (200, 209)]
    assert cds_tx_coords(cds, PLUS_EXONS, "+") == (11, 30)


def test_cds_tx_coords_minus():
    # minus strand CDS blocks
    cds = [(200, 209), (110, 119)]
    start, end = cds_tx_coords(cds, MINUS_EXONS, "-")
    assert start < end
    assert (end - start + 1) == 20
