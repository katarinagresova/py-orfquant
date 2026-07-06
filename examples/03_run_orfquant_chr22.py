"""End-to-end py-orfquant on a real genomic Ribo-seq BAM (chr22 fixture).

This is the full ORFquant-equivalent pipeline: genomic BAM + GENCODE GTF + genome
FASTA + P-site offset table  ->  P-site tracks  ->  region selection  ->  ORF
detection  ->  classification + quantification  ->  output files.

It runs on the committed chr22 test fixtures (a MYH9 / EIF3D / APOL-cluster
window) and needs the chr22 genome FASTA — set PYORFQUANT_CHR22_FASTA or place it
at the default resources path. Outputs (TSV / GTF / protein FASTA / BED12) go to
examples/output/.

    uv run python examples/03_run_orfquant_chr22.py
"""

from __future__ import annotations

import os
from pathlib import Path

from pyorfquant import (
    load_annotation,
    psites_from_bam,
    read_offsets,
    run_orfquant,
    write_bed12,
    write_detected_gtf,
    write_protein_fasta,
    write_results_table,
)

ROOT = Path(__file__).resolve().parent.parent
FIX = ROOT / "tests" / "data" / "fixtures"
OUT = Path(__file__).parent / "output"
OUT.mkdir(exist_ok=True)

_FASTA_CANDIDATES = (
    os.environ.get("PYORFQUANT_CHR22_FASTA", ""),
    "/fast/AG_Ohler/Katarina/wf-transcode-ribostan/resources/"
    "GRCh38.primary_assembly.genome.subset.fa",
    "/fast/home/k/kgresov/RiboStan/chr22.fa",
)


def find_fasta() -> str | None:
    for c in _FASTA_CANDIDATES:
        if c and Path(c).exists():
            return c
    return None


def main() -> None:
    fasta = find_fasta()
    if fasta is None:
        print("chr22 genome FASTA not found; set PYORFQUANT_CHR22_FASTA. Skipping.")
        return

    gtf = FIX / "chr22_region.gtf"
    bam = FIX / "chr22_region.bam"
    offsets = read_offsets(str(FIX / "rl_cutoff.txt"))

    print("[1] loading annotation ...")
    anno = load_annotation(str(gtf), fasta)
    print(f"    {len(anno.transcript_ids())} transcripts, "
          f"{len(anno.coding_transcript_ids())} coding, stop_in_gtf={anno.stop_in_gtf}")

    print("[2] computing P-site tracks from the genomic BAM ...")
    tracks = psites_from_bam(str(bam), anno, offsets)
    print(f"    {tracks.n_psites()} P-sites; "
          f"{len(tracks.all)} positions (all), {len(tracks.unique)} (unique)")

    print("[3] detecting + classifying + quantifying ORFs ...")
    result = run_orfquant(anno, tracks=tracks)
    cols = ["transcript_id", "gene_name", "start", "end", "category_tx",
            "pval", "p_sites", "orfs_pM"]
    print(result.orfs[cols].to_string(index=False))

    print("\n[4] writing outputs ...")
    write_results_table(result, str(OUT / "chr22_orfs.tsv"))
    write_detected_gtf(result, str(OUT / "chr22_orfs.gtf"))
    write_protein_fasta(result, str(OUT / "chr22_orfs.faa"))
    write_bed12(result, str(OUT / "chr22_orfs.bed"))
    print(f"    wrote chr22_orfs.{{tsv,gtf,faa,bed}} to {OUT}/")


if __name__ == "__main__":
    main()
