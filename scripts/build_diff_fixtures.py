#!/usr/bin/env python
"""Build the chr22 *disagreement* test fixture for py-orfquant.

Where ``build_uorf_fixtures.py`` packs genes py-orfquant already reproduces, this
builder carves the chr22 genes where py-orfquant and ORFquant *disagreed* on the
whole-genome ``SRR15513199`` run (see the TransCODE benchmark comparison TSV).
Each gene isolates one class of ORF-calling divergence so the divergence can be
reproduced on a tiny committed fixture, turned into a ground-truth test, and
driven to zero:

    PPM1F   start-codon pick, same tx (ENST00000263212.10)
            py: 151 N_truncation   vs   ORFquant: 118 ORF_annotated
    THOC5   representative-isoform pick (both ORF_annotated)
            py: ENST00000490103.6   vs   ORFquant: ENST00000397872.5
    ARVCF   representative-isoform pick (both N_truncation)
            py: ENST00000406522.5   vs   ORFquant: ENST00000263207.8
    UBE2L3  py-only ORF_annotated (ENST00000458578.6, strong pval ~9e-4)
    TBX1    py-only N_truncation   (pval ~0.016)
    DGCR2   py-only uORF           (pval ~0.025)
    RRP7BP  py-only novel          (borderline pval ~0.042)
    VWFP1   py-only novel          (borderline pval ~0.049)
    A4GALT  ORFquant-only uORF     (borderline pval ~0.043; py missed it)

Same carving recipe as build_uorf_fixtures.py: reads over each (padded) gene
span, chr22-only BAM, the sample's real RiboseQC P-site offsets. Feeds
``dump_orfquant_diff_ground_truth.R`` and the ``chr22_diff_*`` conftest fixtures.

Run once (machine-specific source paths below):
    .venv/bin/python scripts/build_diff_fixtures.py
"""

from __future__ import annotations

import collections
import re
import shutil
from pathlib import Path

import pysam

# --- sources (machine-specific; only needed to (re)build fixtures) ----------
# Full-feature GENCODE GTF, as in build_uorf_fixtures.py: both py-orfquant and
# the R ground-truth chain read this same fixture GTF, so the truth is self
# consistent (the whole-genome run's gffread-stripped matchchrs GTF is missing
# the stop_codon feature py-orfquant needs).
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
GENES = {
    "PPM1F", "THOC5", "ARVCF", "UBE2L3", "TBX1", "DGCR2", "RRP7BP", "VWFP1",
    "A4GALT",
}
MARGIN = 500  # bp padding each gene span when fetching reads

OUT = Path(__file__).resolve().parent.parent / "tests" / "data" / "fixtures"
GTF_OUT = OUT / "chr22_diff_region.gtf"
BAM_OUT = OUT / "chr22_diff_region.bam"
RLCUT_OUT = OUT / "chr22_diff_rl_cutoff.txt"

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
                if key in seen:  # spans may overlap after padding; keep reads unique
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
