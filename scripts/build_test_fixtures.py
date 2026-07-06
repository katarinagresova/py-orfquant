#!/usr/bin/env python
"""Build small chr22 test fixtures for py-orfquant ground-truth tests.

Extracts a multi-gene window of chr22 (real GENCODE v47 annotation + real
Ribo-seq reads from a GENCODE Pilot sample) small enough to commit, plus a
metagene-derived P-site offset table. These fixtures feed both the R
ground-truth chain (``dump_orfquant_ground_truth.R``) and the Python tests, so
they must be byte-identical inputs to both.

Run once:
    .venv/bin/python scripts/build_test_fixtures.py
"""

from __future__ import annotations

import collections
import re
from pathlib import Path

import pysam

# --- sources (machine-specific; only needed to (re)build fixtures) ----------
RES = Path("/fast/AG_Ohler/Katarina/wf-transcode-ribostan/resources")
GTF_IN = RES / "gencode.v47.annotation.subset.gtf"
FASTA = RES / "GRCh38.primary_assembly.genome.subset.fa"
BAM_IN = Path(
    "/fast/AG_Ohler/Katarina/wf-transcode-ribostan/data/"
    "GENCODE_Pilot_PIII/bam/Ribo/SRR15513197.Aligned.sortedByCoord.out.bam"
)

CHROM = "chr22"
WIN_LO, WIN_HI = 36_050_000, 36_600_000  # MYH9, APOL cluster, TXN2, EIF3D, ...

OUT = Path(__file__).resolve().parent.parent / "tests" / "data" / "fixtures"


def select_genes(gtf_in: Path, lo: int, hi: int):
    """Return (transcript_ids kept, list of GTF lines) for genes over [lo,hi]."""
    gene_span: dict[str, tuple[int, int]] = {}
    gene_lines: dict[str, list[str]] = collections.defaultdict(list)
    for line in gtf_in.open():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if f[0] != CHROM:
            continue
        gid = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        s, e = int(f[3]), int(f[4])
        cur = gene_span.get(gid, (s, e))
        gene_span[gid] = (min(cur[0], s), max(cur[1], e))
        gene_lines[gid].append(line)
    keep_lines: list[str] = []
    tx_ids: set[str] = set()
    for gid, (gs, ge) in gene_span.items():
        if ge < lo or gs > hi:
            continue
        for line in gene_lines[gid]:
            keep_lines.append(line)
            m = re.search(r'transcript_id "([^"]+)"', line)
            if m:
                tx_ids.add(m.group(1))
    return tx_ids, keep_lines


def region_bounds(lines: list[str]) -> tuple[int, int]:
    lo = min(int(x.split("\t")[3]) for x in lines)
    hi = max(int(x.split("\t")[4]) for x in lines)
    return lo, hi


def extract_reads(bam_in: Path, lo: int, hi: int, out_bam: Path) -> int:
    src = pysam.AlignmentFile(str(bam_in), "rb")
    # header restricted to CHROM keeps the fixture tiny and self-describing.
    hdr = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CHROM, "LN": src.get_reference_length(CHROM)}],
    }
    tmp = out_bam.with_suffix(".unsorted.bam")
    n = 0
    with pysam.AlignmentFile(str(tmp), "wb", header=hdr) as dst:
        for r in src.fetch(CHROM, lo, hi):
            if r.is_secondary or r.is_supplementary:
                continue
            a = pysam.AlignedSegment(dst.header)
            a.query_name = r.query_name
            a.flag = r.flag
            a.reference_id = 0
            a.reference_start = r.reference_start
            a.mapping_quality = r.mapping_quality
            a.cigar = r.cigartuples
            a.query_sequence = r.query_sequence
            a.query_qualities = r.query_qualities
            md = r.get_tag("MD") if r.has_tag("MD") else None
            nh = r.get_tag("NH") if r.has_tag("NH") else None
            tags = []
            if md is not None:
                tags.append(("MD", md))
            if nh is not None:
                tags.append(("NH", nh, "i"))
            a.set_tags(tags)
            dst.write(a)
            n += 1
    pysam.sort("-o", str(out_bam), str(tmp))
    pysam.index(str(out_bam))
    tmp.unlink()
    return n


def cds_starts(lines: list[str]):
    """First-nt genomic position of each transcript's annotated start codon."""
    cds = collections.defaultdict(list)
    strand = {}
    for line in lines:
        f = line.split("\t")
        if f[2] != "CDS":
            continue
        tx = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        cds[tx].append((int(f[3]), int(f[4])))
        strand[tx] = f[6]
    starts = []
    for tx, blocks in cds.items():
        blocks.sort()
        if strand[tx] == "+":
            starts.append((strand[tx], blocks[0][0]))
        else:
            starts.append((strand[tx], blocks[-1][1]))
    return starts


def metagene_offsets(bam: Path, starts, out_txt: Path):
    """Per-read-length P-site offset = 5'-end distance to start-codon peak.

    For each read length, histogram (start_first_nt - read_5'_nt) for reads
    whose 5' end lands near an annotated start; the mode is the offset. This is
    a standard start-codon metagene calibration (ORFquant itself takes offsets
    as input; RiboseQC computes them the same way).
    """
    sf = pysam.AlignmentFile(str(bam), "rb")
    plus = [p for st, p in starts if st == "+"]
    minus = [p for st, p in starts if st == "-"]
    dist = collections.defaultdict(collections.Counter)
    for st, p in starts:
        for r in sf.fetch(CHROM, max(0, p - 40), p + 40):
            if r.is_reverse != (st == "-"):
                continue
            L = r.query_length
            if not (25 <= L <= 32):
                continue
            five = r.reference_start + 1 if st == "+" else r.reference_end
            d = (p - five) if st == "+" else (five - p)
            if 0 <= d <= 25:
                dist[L][d] += 1
    _ = (plus, minus)
    # P-site offsets for 26-32 nt footprints are physically ~9-15 nt from the
    # 5' end; constrain the arg-max to that band so sparse lengths don't lock
    # onto a spurious d=0. Lengths without enough start-proximal reads inherit
    # the offset of the best-supported length (12 for these data).
    rows = []
    band = range(9, 16)
    for L in sorted(dist):
        cand = [(dist[L].get(d, 0), d) for d in band]
        cnt, off = max(cand)
        if cnt >= 10:
            rows.append((L, off, cnt))
    if rows:
        default = max(rows, key=lambda x: x[2])[1]
    else:
        default = 12
    have = {L for L, _, _ in rows}
    for L in range(26, 32):
        if L not in have:
            rows.append((L, default, 0))
    rows = sorted((L, off) for L, off, _ in rows)
    with out_txt.open("w") as fh:
        fh.write("read_length\tcutoff\tcompartment\n")
        for L, off in rows:
            fh.write(f"{L}\t{off}\tnucl\n")
    return rows


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    tx_ids, lines = select_genes(GTF_IN, WIN_LO, WIN_HI)
    gtf_out = OUT / "chr22_region.gtf"
    gtf_out.write_text("".join(lines))
    lo, hi = region_bounds(lines)
    print(f"selected {len(tx_ids)} transcripts, span {CHROM}:{lo}-{hi}")

    bam_out = OUT / "chr22_region.bam"
    n = extract_reads(BAM_IN, lo, hi, bam_out)
    print(f"wrote {n} reads -> {bam_out} ({bam_out.stat().st_size/1e6:.1f} MB)")

    rows = metagene_offsets(bam_out, cds_starts(lines), OUT / "rl_cutoff.txt")
    print("offset table (read_length, cutoff):", rows)


if __name__ == "__main__":
    main()
