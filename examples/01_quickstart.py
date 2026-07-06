"""py-orfquant quickstart: end-to-end on a small synthetic genome + visualisations.

Runnable with no external data:

    uv run python examples/01_quickstart.py

It builds a tiny indexed FASTA + GTF (a plus-strand gene with a uORF in its 5'UTR
and an annotated CDS), runs the ORF-detection + classification pipeline on
synthetic periodic P-site coverage, and writes plots to examples/output/.

For the full pipeline on a real genomic Ribo-seq BAM (P-sites -> ORFs ->
GTF/FASTA/BED), see `examples/03_run_orfquant_chr22.py` and the `py-orfquant` CLI.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import numpy as np
import pysam

from pyorfquant import (
    find_orfs,
    load_annotation,
    orf_periodicity,
)
from pyorfquant.pipeline import detect_and_classify

OUT = Path(__file__).parent / "output"
OUT.mkdir(exist_ok=True)


def build_synthetic(dirpath: Path) -> tuple[str, str]:
    """A 1 kb chromosome with a +strand gene (uORF + CDS)."""
    utr = "CACACACAC" + "ATGGCTGCTGCTTAA" + "CAC" * 12  # uORF at 10-21
    cds = "ATG" + "GCT" * 78 + "TAA"                     # CDS 61-300
    t1 = utr + cds
    genome = list("A" * 1000)
    for i, b in enumerate(t1):
        genome[i] = b
    fasta = dirpath / "synth.fa"
    fasta.write_text(">chrT\n" + "".join(genome) + "\n")
    pysam.faidx(str(fasta))
    gtf = dirpath / "synth.gtf"
    attr = ('gene_id "G1"; transcript_id "T1"; gene_name "GENE1"; '
            'gene_type "protein_coding"; transcript_type "protein_coding";')
    gtf.write_text(
        f"chrT\tsy\texon\t1\t300\t.\t+\t.\t{attr}\n"
        f"chrT\tsy\tCDS\t61\t300\t.\t+\t0\t{attr}\n"
    )
    return str(gtf), str(fasta)


def main() -> None:
    print("=" * 70)
    print("py-orfquant quickstart")
    print("=" * 70)

    with tempfile.TemporaryDirectory() as td:
        gtf, fasta = build_synthetic(Path(td))

        # 1. Load annotation
        anno = load_annotation(gtf, fasta)
        print(f"\n[1] Loaded annotation: {len(anno.transcript_ids())} transcripts, "
              f"{len(anno.coding_transcript_ids())} coding, "
              f"stop_in_gtf={anno.stop_in_gtf}")

        # 2. Enumerate ORFs in the transcript (ATG starts)
        from pyorfquant.annotation import transcript_sequence
        from pyorfquant.sequence import Genome
        with Genome(fasta) as g:
            seq = transcript_sequence(anno, "T1", g)
        orfs = find_orfs("T1", seq, start_codons=("ATG",))
        print(f"\n[2] find_orfs on T1: {len(orfs)} candidate ORFs")
        print(orfs[["orf_id", "start", "end", "frame"]].to_string(index=False))

        # 3. Periodicity F-test on synthetic frame-0 coverage
        cov = np.zeros(len(seq))
        cov[[p - 1 for p in range(1, len(seq) + 1) if p % 3 == 1]] = 5.0
        stats = orf_periodicity(cov[9:21])  # the uORF slice (10-21)
        print(f"\n[3] uORF periodicity: F={stats['fstat']:.1f}, "
              f"p={stats['pval']:.2e}, in-frame={stats['in_frame_fraction']:.2f}")

        # 4. End-to-end detect + classify
        result = detect_and_classify(anno, {"T1": cov})
        print("\n[4] detect_and_classify results:")
        print(result.orfs[["orf_id", "category_tx", "pval", "p_sites",
                           "in_frame_fraction"]].to_string(index=False))

        # 5. Visualisations
        _make_plots(result, cov)

    # optional: real chr22 annotation if available
    _maybe_chr22()

    print(f"\nDone. Plots written to {OUT}/")


def _make_plots(result, cov):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("\n[5] matplotlib not installed (pip install py-orfquant[viz]); "
              "skipping plots")
        return
    from pyorfquant.plots import (
        plot_category_composition,
        plot_frame_profile,
        plot_orf_coverage,
    )

    fig, axes = plt.subplots(1, 3, figsize=(16, 4))
    plot_category_composition(result.orfs, ax=axes[0])
    plot_frame_profile(cov[60:300], ax=axes[1])  # CDS coverage frame profile
    plot_orf_coverage(cov[9:21], ax=axes[2])     # uORF coverage
    axes[2].set_title("uORF (10-21) P-sites")
    fig.tight_layout()
    fig.savefig(OUT / "quickstart.png", dpi=120)
    plt.close(fig)
    print(f"\n[5] wrote {OUT / 'quickstart.png'}")


def _maybe_chr22():
    fixture_gtf = Path(__file__).resolve().parent.parent / "tests" / "data" / \
        "fixtures" / "chr22_region.gtf"
    if not fixture_gtf.exists():
        return
    print("\n[bonus] Real chr22 GENCODE fixtures are present.")
    print("  Run the full genomic-BAM pipeline (P-sites -> ORFs -> GTF/FASTA/BED)")
    print("  with:  uv run python examples/03_run_orfquant_chr22.py")
    print("  or the CLI:  py-orfquant --gtf ... --fasta ... --bam ... --offsets ... --out ...")


if __name__ == "__main__":
    main()
