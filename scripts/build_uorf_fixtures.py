#!/usr/bin/env python
"""Build the chr22 *multi-ORF / uORF* test fixture for py-orfquant.

The committed chr22 fixture (``build_test_fixtures.py``) is shallow: one ORF per
gene, no clean out-of-CDS uORF, no overlapping ORFs. This builder carves a
second, richer chr22 fixture from the deeper TransCODE pilot sample
(``SRR15513199``) whose whole-genome ORFquant run *does* call uORFs, dORFs,
overlapping and nested ORFs. It packs seven well-expressed chr22 genes that
between them exercise the paths the shallow fixture misses:

    TCN2    uORF + annotated CDS      (clean out-of-CDS uORF)
    RANBP1  2x annotated + dORF       (multi-ORF gene, representative isoform)
    TXNRD2  nested + novel + trunc    (nested ORF, multi-ORF)
    PISD    trunc + overl_dORF        (overlapping dORF; last-true-wins classify)
    PPIL2   2x dORF
    DDT     novel + annotated
    TOP3B   annotated + dORF

Reads are pulled only over those gene spans, so the BAM stays small enough to
commit. Offsets are the sample's real RiboseQC P-site offsets (reused from the
transcode_benchmark run), so py-orfquant and the R ground-truth chain place
P-sites identically. Same fixtures feed ``dump_orfquant_uorf_ground_truth.R``.

Run once (machine-specific source paths below):
    .venv/bin/python scripts/build_uorf_fixtures.py
"""

from __future__ import annotations

import collections
import re
import shutil
from pathlib import Path

import pysam

# --- sources (machine-specific; only needed to (re)build fixtures) ----------
# Full-feature GENCODE GTF (gene/transcript/exon/CDS/UTR/start_codon/stop_codon).
# The RiboseQC `...matchchrs.gtf` the whole-genome run used is gffread-stripped
# (transcript/exon/CDS only) and the ORFquant annotation chain chokes on a
# subset of it -- and py-orfquant relies on the stop_codon feature (stop_in_gtf).
# Both tools read this same fixture GTF, so the ground truth stays self-consistent.
GTF_IN = Path(
    "/fast/AG_Ohler/gabriel/gencode_pilot/resources/gencode.v47.annotation.gtf"
)
BAM_IN = Path(
    "/fast/home/k/kgresov/py-orfquant/transcode_benchmark/data/bam/"
    "SRR15513199.Aligned.sortedByCoord.out.bam"
)
OFFSETS_IN = Path(
    "/fast/home/k/kgresov/py-orfquant/transcode_benchmark/results/"
    "SRR15513199.Aligned.sortedByCoord.out/offsets.tsv"
)

CHROM = "chr22"
GENES = {"TCN2", "RANBP1", "TXNRD2", "PISD", "PPIL2", "DDT", "TOP3B"}
MARGIN = 500  # bp padding each gene span when fetching reads

OUT = Path(__file__).resolve().parent.parent / "tests" / "data" / "fixtures"
GTF_OUT = OUT / "chr22_uorf_region.gtf"
BAM_OUT = OUT / "chr22_uorf_region.bam"
RLCUT_OUT = OUT / "chr22_uorf_rl_cutoff.txt"

RX_GENE_NAME = re.compile(r'gene_name "([^"]+)"')


def select_genes(gtf_in: Path):
    """GTF lines for every gene whose ``gene_name`` is in GENES; plus per-gene spans."""
    gene_lines: dict[str, list[str]] = collections.defaultdict(list)
    gene_span: dict[str, tuple[int, int]] = {}
    for line in gtf_in.open():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        if f[0] != CHROM:
            continue
        m = RX_GENE_NAME.search(f[8])
        if not m or m.group(1) not in GENES:
            continue
        gn = m.group(1)
        gene_lines[gn].append(line)
        s, e = int(f[3]), int(f[4])
        cur = gene_span.get(gn, (s, e))
        gene_span[gn] = (min(cur[0], s), max(cur[1], e))
    missing = GENES - set(gene_lines)
    if missing:
        raise SystemExit(f"genes not found in {gtf_in}: {sorted(missing)}")
    keep = [ln for gn in gene_lines for ln in gene_lines[gn]]
    return keep, gene_span


def extract_reads(bam_in: Path, spans: dict[str, tuple[int, int]], out_bam: Path) -> int:
    """Copy primary reads over each (padded) gene span into a chr22-only BAM."""
    src = pysam.AlignmentFile(str(bam_in), "rb")
    hdr = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"SN": CHROM, "LN": src.get_reference_length(CHROM)}],
    }
    seen: set[tuple] = set()
    tmp = out_bam.with_suffix(".unsorted.bam")
    n = 0
    with pysam.AlignmentFile(str(tmp), "wb", header=hdr) as dst:
        for lo, hi in spans.values():
            for r in src.fetch(CHROM, max(0, lo - MARGIN), hi + MARGIN):
                if r.is_secondary or r.is_supplementary:
                    continue
                key = (r.query_name, r.reference_start, r.flag, r.cigarstring)
                if key in seen:  # spans are disjoint, but guard against overlap/pad
                    continue
                seen.add(key)
                a = pysam.AlignedSegment(dst.header)
                a.query_name = r.query_name
                a.flag = r.flag
                a.reference_id = 0
                a.reference_start = r.reference_start
                a.mapping_quality = r.mapping_quality
                a.cigar = r.cigartuples
                a.query_sequence = r.query_sequence
                a.query_qualities = r.query_qualities
                tags = []
                if r.has_tag("MD"):
                    tags.append(("MD", r.get_tag("MD")))
                if r.has_tag("NH"):
                    tags.append(("NH", r.get_tag("NH"), "i"))
                a.set_tags(tags)
                dst.write(a)
                n += 1
    pysam.sort("-o", str(out_bam), str(tmp))
    pysam.index(str(out_bam))
    tmp.unlink()
    return n


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    keep, spans = select_genes(GTF_IN)
    GTF_OUT.write_text("".join(keep))
    span_str = ", ".join(f"{g}:{lo}-{hi}" for g, (lo, hi) in sorted(spans.items()))
    print(f"selected {len(GENES)} genes ({len(keep)} GTF lines): {span_str}")

    n = extract_reads(BAM_IN, spans, BAM_OUT)
    print(f"wrote {n} reads -> {BAM_OUT} ({BAM_OUT.stat().st_size / 1e6:.2f} MB)")

    shutil.copyfile(OFFSETS_IN, RLCUT_OUT)
    print(f"copied offsets -> {RLCUT_OUT}")


if __name__ == "__main__":
    main()
