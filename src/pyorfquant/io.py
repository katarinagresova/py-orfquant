"""Output writers for detected ORFs.

Reproduces ORFquant's ``run_ORFquant`` outputs: a results table, a protein
FASTA, a detected-ORF GTF and a BED12 track. The GTF/FASTA header format follows
ORFquant (``ORF_id_tr|gene_biotype|gene_id|ORF_category_Gen|ORF_category_Tx``).
Genomic coordinates come from :attr:`ORFquantResult.genomic` (per-ORF exon
blocks, 1-based closed, ascending genomic order).
"""

from __future__ import annotations

import pandas as pd

from .models import ORFquantResult


def write_results_table(result: ORFquantResult, path: str) -> None:
    """Write the detected-ORF table to parquet (``.parquet``) or TSV."""
    if path.endswith(".parquet"):
        result.orfs.to_parquet(path, index=False)
    else:
        result.orfs.to_csv(path, sep="\t", index=False)


def _get(row, key, default=None):
    """Fetch ``key`` from a pandas Series/dict row, treating NaN as missing."""
    val = row.get(key, default) if hasattr(row, "get") else default
    if val is None:
        return default
    if not isinstance(val, str):
        try:
            if pd.isna(val):
                return default
        except (TypeError, ValueError):
            pass
    return val


def _orf_header(row) -> str:
    """ORFquant FASTA/GTF id: ``ORF_id|gene_biotype|gene_id|cat_gen|cat_tx``."""
    return "|".join([
        str(_get(row, "orf_id", "")),
        str(_get(row, "gene_biotype", "NA")),
        str(_get(row, "gene_id", "NA")),
        str(_get(row, "category_gen", _get(row, "category_tx", "NA"))),
        str(_get(row, "category_tx", "NA")),
    ])


def write_protein_fasta(result: ORFquantResult, path: str, width: int = 60) -> None:
    """Write ORF protein sequences to FASTA (ORFquant header format)."""
    with open(path, "w") as fh:
        for _, row in result.orfs.iterrows():
            protein = str(_get(row, "protein", "") or "")
            fh.write(f">{_orf_header(row)}\n")
            for i in range(0, len(protein), width):
                fh.write(protein[i : i + width] + "\n")


def write_detected_gtf(
    result: ORFquantResult, path: str, source: str = "pyorfquant"
) -> None:
    """Write detected ORFs as a GTF (one ``transcript`` + per-block ``CDS`` lines).

    Uses the genome-space blocks in ``result.genomic``; each ORF becomes a
    ``transcript`` spanning its blocks and one ``CDS`` feature per block.
    """
    orf_meta = result.orfs.set_index("orf_id")
    with open(path, "w") as fh:
        for orf_id, blocks in result.genomic.items():
            if blocks.empty:
                continue
            row = orf_meta.loc[orf_id] if orf_id in orf_meta.index else {}
            seqname = blocks["seqname"].iloc[0]
            strand = blocks["strand"].iloc[0]
            attr = (
                f'gene_id "{_get(row, "gene_id", "NA")}"; '
                f'transcript_id "{orf_id}"; '
                f'reference_transcript "{_get(row, "transcript_id", orf_id)}"; '
                f'gene_name "{_get(row, "gene_name", "NA")}"; '
                f'ORF_category "{_get(row, "category_tx", "NA")}";'
            )
            span_lo = int(blocks["start"].min())
            span_hi = int(blocks["end"].max())
            fh.write(
                f"{seqname}\t{source}\ttranscript\t{span_lo}\t{span_hi}\t.\t"
                f"{strand}\t.\t{attr}\n"
            )
            for b in blocks.sort_values("start").itertuples(index=False):
                fh.write(
                    f"{seqname}\t{source}\tCDS\t{int(b.start)}\t{int(b.end)}\t.\t"
                    f"{strand}\t.\t{attr}\n"
                )


def write_bed12(result: ORFquantResult, path: str) -> None:
    """Write detected ORFs as a BED12 track (blocks as exons)."""
    orf_meta = result.orfs.set_index("orf_id")
    with open(path, "w") as fh:
        for orf_id, blocks in result.genomic.items():
            if blocks.empty:
                continue
            b = blocks.sort_values("start").reset_index(drop=True)
            seqname = b["seqname"].iloc[0]
            strand = b["strand"].iloc[0]
            chrom_start = int(b["start"].min()) - 1  # BED is 0-based
            chrom_end = int(b["end"].max())
            sizes = [int(e - s + 1) for s, e in zip(b["start"], b["end"], strict=True)]
            starts = [int(s - 1 - chrom_start) for s in b["start"]]
            row = orf_meta.loc[orf_id] if orf_id in orf_meta.index else {}
            score = int(min(1000, round(float(_get(row, "orfs_pM", 0) or 0))))
            fh.write(
                "\t".join([
                    seqname, str(chrom_start), str(chrom_end), str(orf_id),
                    str(score), strand, str(chrom_start), str(chrom_end), "0",
                    str(len(sizes)),
                    ",".join(map(str, sizes)) + ",",
                    ",".join(map(str, starts)) + ",",
                ]) + "\n"
            )
