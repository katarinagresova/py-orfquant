"""Sequence access and translation.

Reproduces ORFquant's FASTA access (``FaFile_Circ`` / ``getSeq``) and
``Biostrings::translate``. Uses ``pysam.FastaFile`` for indexed random access.

Key ORFquant behaviours reproduced:
- Strand-aware extraction: minus-strand sequences are reverse-complemented
  (ORFquant's ``getSeq`` does this manually because ``scanFa`` does not).
- Alternative initiation codons: ``Biostrings::translate`` with the default
  ``no.init.codon = FALSE`` translates a leading TTG/CTG as ``M``. ORF finding,
  however, detects starts by ``residue == "M"`` after translating each frame, so
  under the standard code only ATG initiates (``get_orfs`` §3). We expose an
  ``init_codons`` policy to switch between ATG-only and near-cognate starts.
- Circular chromosomes: a single wrap past the chromosome end is spliced back to
  position 1 (organellar contigs). Double-wrap is unsupported (as in ORFquant).

NCBI genetic-code tables 1/2/3/5 are provided (the ones ORFquant selects per
chromosome).
"""

from __future__ import annotations

from functools import cache

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    """Reverse complement of a DNA string (IUPAC N preserved)."""
    return seq.translate(_COMPLEMENT)[::-1]


# --- Genetic codes (NCBI translation tables ORFquant uses) -------------------
# Base standard code (table 1); alternatives below patch specific codons.
_STANDARD = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


@cache
def genetic_code(table_id: str = "1") -> dict[str, str]:
    """Return an NCBI genetic-code table as a codon->aa dict.

    Supports ORFquant's per-chromosome selections: ``"1"`` standard,
    ``"2"`` vertebrate mitochondrial, ``"3"`` yeast mitochondrial,
    ``"5"`` invertebrate mitochondrial.

    Memoised: the returned dict is shared across callers (``translate`` /
    ``find_orfs`` call this per codon-scan) and must be treated as read-only.
    """
    code = dict(_STANDARD)
    tid = str(table_id)
    if tid == "1":
        return code
    if tid == "2":  # vertebrate mitochondrial
        code.update({"AGA": "*", "AGG": "*", "ATA": "M", "TGA": "W"})
    elif tid == "3":  # yeast mitochondrial
        code.update({"ATA": "M", "CTT": "T", "CTC": "T", "CTA": "T",
                     "CTG": "T", "TGA": "W", "CGA": "*", "CGC": "*"})
    elif tid == "5":  # invertebrate mitochondrial
        code.update({"AGA": "S", "AGG": "S", "ATA": "M", "TGA": "W"})
    else:
        raise ValueError(f"unsupported genetic code table {table_id!r}")
    return code


# Standard alternative initiation codons (NCBI: ATG, and near-cognate CTG/TTG/GTG
# for some tables). ORFquant restricts to ATG when canonical_start_only=True.
NEAR_COGNATE_STARTS = ("ATG", "CTG", "GTG", "TTG")


def translate(
    seq: str,
    table_id: str = "1",
    to_stop: bool = False,
    solve_fuzzy: bool = True,
) -> str:
    """Translate a DNA string to amino acids.

    Mirrors ``Biostrings::translate`` for the standard path: trailing partial
    codons are dropped; ``*`` marks stops. With ``solve_fuzzy`` (ORFquant uses
    ``if.fuzzy.codon="solve"``), codons containing IUPAC ambiguity that still map
    to a unique amino acid are resolved; otherwise they become ``X``.

    Parameters
    ----------
    seq : str
        DNA sequence (any case).
    table_id : str
        NCBI genetic-code table id.
    to_stop : bool
        Stop translation at the first stop codon (exclude it).
    solve_fuzzy : bool
        Resolve ambiguous codons to a unique aa where possible.
    """
    code = genetic_code(table_id)
    s = seq.upper()
    n = len(s) - (len(s) % 3)
    out: list[str] = []
    for i in range(0, n, 3):
        codon = s[i : i + 3]
        aa = code.get(codon)
        if aa is None:
            aa = _resolve_fuzzy(codon, code) if solve_fuzzy else "X"
        if to_stop and aa == "*":
            break
        out.append(aa)
    return "".join(out)


def _resolve_fuzzy(codon: str, code: dict[str, str]) -> str:
    """Resolve an ambiguous codon to a unique aa, else 'X'."""
    iupac = {
        "A": "A", "C": "C", "G": "G", "T": "T",
        "R": "AG", "Y": "CT", "S": "GC", "W": "AT", "K": "GT", "M": "AC",
        "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
    }
    try:
        options = [iupac[b] for b in codon]
    except KeyError:
        return "X"
    aas = {
        code.get(a + b + c, "X")
        for a in options[0]
        for b in options[1]
        for c in options[2]
    }
    return aas.pop() if len(aas) == 1 else "X"


class Genome:
    """Indexed genome FASTA with strand-aware, splice-aware extraction.

    Wraps ``pysam.FastaFile``. Reproduces ORFquant's ``FaFile_Circ`` semantics
    (manual reverse-complement on the minus strand; single circular wrap for
    organellar contigs).

    Parameters
    ----------
    fasta_path : str
        Path to an indexed ``.fa`` (a ``.fai`` is created if missing).
    circular : set[str] | None
        seqnames to treat as circular.
    """

    def __init__(self, fasta_path: str, circular: set[str] | None = None):
        import pysam  # local import: keeps import-time deps light

        self.path = fasta_path
        self._fa = pysam.FastaFile(fasta_path)
        self.circular = set(circular or ())
        self.lengths = dict(zip(self._fa.references, self._fa.lengths, strict=True))

    def seq(self, seqname: str, start: int, end: int, strand: str = "+") -> str:
        """Return the sequence for a 1-based closed interval, strand-aware.

        Handles a single wrap past the end of a circular chromosome.
        """
        length = self.lengths[seqname]
        if end > length:
            if seqname not in self.circular:
                raise ValueError(
                    f"range {seqname}:{start}-{end} extends past chromosome end "
                    f"({length}) and {seqname} is not circular"
                )
            head = self._fa.fetch(seqname, start - 1, length)
            wrap_end = end - length
            if wrap_end > length:
                raise NotImplementedError("ranges wrapping twice are not supported")
            tail = self._fa.fetch(seqname, 0, wrap_end)
            fwd = head + tail
        else:
            fwd = self._fa.fetch(seqname, start - 1, end)
        return revcomp(fwd) if strand == "-" else fwd

    def transcript_seq(self, exons: list[tuple[str, int, int, str]]) -> str:
        """Splice exon blocks into a 5'->3' transcript sequence.

        Parameters
        ----------
        exons : list of (seqname, start, end, strand)
            Exon blocks **in transcript (5'->3') order**. For a minus-strand
            transcript that means descending genomic coordinate. Each block is
            reverse-complemented individually when on the minus strand, matching
            ``GenomicFeatures::extractTranscriptSeqs``.
        """
        return "".join(self.seq(sn, st, en, sd) for sn, st, en, sd in exons)

    def close(self) -> None:
        self._fa.close()

    def __enter__(self) -> Genome:
        return self

    def __exit__(self, *exc: object) -> None:
        self.close()
