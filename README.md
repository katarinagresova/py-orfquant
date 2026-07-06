# py-orfquant

A Python reimplementation of **[ORFquant](https://github.com/ohlerlab/ORFquant)**
(Calviello *et al.*), the lab's trusted splice-aware ORF/uORF detection and
translatome-quantification tool for Ribo-seq data.

The goal is ORFquant's **functionality and numerical results** — de-novo ORF
discovery, 3-nt periodicity translation calling, ORF quantification, and
classification of each ORF relative to the annotated CDS (**uORF / dORF /
extension / nested / novel**) — in fast, modular, well-documented Python, without
ORFquant's heavy/broken R dependency chain or ~10 h runtime.

It is **not** a line-by-line R port. See [`docs/DESIGN.md`](docs/DESIGN.md).

## Why this exists

ORFquant is trusted but old and slow. RiboStan was meant to replace it but its
uORF / out-of-CDS calling is broken (dead p-value code, and a minus-strand
exon-ordering regression in the "fixed" branch). ORFquant's CDS-level numbers are
what the lab trusts. `py-orfquant` ports **ORFquant** (the trusted path) rather
than patching RiboStan. Full comparison:
[`docs/ORFQUANT_VS_RIBOSTAN.md`](docs/ORFQUANT_VS_RIBOSTAN.md).

## Documentation

| Doc | Contents |
|---|---|
| [`docs/DESIGN.md`](docs/DESIGN.md) | What we're building, architecture, scope, ground-truth strategy |
| [`docs/ALGORITHMS.md`](docs/ALGORITHMS.md) | ORFquant algorithm reference (the spec we implement against) |
| [`docs/ORFQUANT_VS_RIBOSTAN.md`](docs/ORFQUANT_VS_RIBOSTAN.md) | Functional & implementation comparison |
| [`docs/OPEN_ISSUES.md`](docs/OPEN_ISSUES.md) | ORFquant bugs/quirks + py-orfquant TODOs |
| [`docs/RIBOSTAN_DIFFERENCES.md`](docs/RIBOSTAN_DIFFERENCES.md) | RiboStan defects we avoid + real differences |
| [`docs/GROUND_TRUTH.md`](docs/GROUND_TRUTH.md) | How reference fixtures are generated from ORFquant |

## Status (v0.1 foundation)

**Implemented + ground-truth-tested against ORFquant:** annotation loading
(GTF→models), ORF enumeration (`get_orfs`), the multitaper periodicity F-test,
splice-aware tx↔genome interval mapping, and the **ORF classification decision
tree** (the uORF/dORF labels).

**Scaffolded (clear `TODO`, tracked in OPEN_ISSUES):** genomic-BAM P-site
pipeline (needs a genomic BAM — the only local one is transcriptomic), full
overlapping-ORF quantification, readthrough, GTF/FASTA writers, CLI. See
[`docs/OPEN_ISSUES.md`](docs/OPEN_ISSUES.md).

## Install (development)

```bash
uv venv --python 3.12
uv pip install -e '.[dev,viz]'
uv run pytest -q
```

## Quick start

```python
import numpy as np
from pyorfquant import load_annotation, find_orfs, classify_orfs
from pyorfquant.pipeline import detect_and_classify

# 1. Load annotation (GTF + indexed genome FASTA)
anno = load_annotation("test.gc32.gtf", "chr22.fa")

# 2. Enumerate ORFs in a transcript sequence
orfs = find_orfs("ENST...", transcript_seq, start_codons=("ATG",))

# 3. End-to-end: detect translated ORFs from transcript-space P-site coverage
#    (coverage_by_tx: {transcript_id -> np.ndarray}) and classify them
result = detect_and_classify(anno, coverage_by_tx)
result.orfs[["orf_id", "category_tx", "pval", "p_sites"]]
```

See [`examples/`](examples/) for a runnable script and a notebook with
visualisations.

## License

GPL-3.0-or-later, matching the original ORFquant package.
