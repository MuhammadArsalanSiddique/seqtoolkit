# seqtoolkit

![Tests](https://github.com/MuhammadArsalanSiddique/seqtoolkit/actions/workflows/tests.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.9%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)

**A small, dependency-free Python toolkit for DNA/RNA sequence analysis** —
GC content, reverse complement, transcription, translation, k-mer counting,
FASTA parsing, and motif search in plain, readable Python.

Built for students learning bioinformatics and computational biology: the
whole library is one short module you can read end to end, and it needs
nothing beyond Python 3.9+.

## Features

- **GC content** — `gc_content(seq)`
- **Reverse complement** — `reverse_complement(seq)` (DNA and RNA)
- **Transcription** — `transcribe(seq)` (DNA to RNA)
- **Translation** — `translate(seq)` using the standard codon table
- **K-mer counting** — `kmer_counts(seq, k)`
- **FASTA parsing** — `parse_fasta(text)`
- **FASTA formatting** — `format_fasta(records, line_width=60)`
- **Motif search** — `find_motif(seq, motif)`, including overlapping matches
-  **Hamming distance** - `hamming_distance(seq1, seq2)`
- **ORF finding** — `find_orfs(seq, min_length=0)` on the forward strand

## Install

seqtoolkit is not on PyPI yet, so install it from source:

```bash
git clone https://github.com/MuhammadArsalanSiddique/seqtoolkit.git
cd seqtoolkit && pip install .
```

## Quick start: DNA/RNA sequence analysis in Python

```python
from seqtoolkit import gc_content, reverse_complement, transcribe, translate, kmer_counts, parse_fasta, format_fasta, find_motif, hamming_distance, find_orfs

gc_content("ATGC")                 # 0.5
reverse_complement("ATGC")         # 'GCAT'
transcribe("ATGC")                 # 'AUGC'
translate("ATGGCTTAA")             # 'MA*'
kmer_counts("ATAT", 2)             # {'AT': 2, 'TA': 1}
parse_fasta(">s1\nATGC\n")        # [('s1', 'ATGC')]
format_fasta([("s1", "ATGC")])    # '>s1\nATGC\n'
find_motif("ATATAT", "ATAT")       # [0, 2]
hamming_distance("ACGT", "AGGT")  # 1
find_orfs("CCATGGCTTAAGG")        # [(2, 11, 'ATGGCTTAA')]  (0-based start, end past stop)
find_orfs("ATGTAAATGGCTTAA", min_length=9)  # [(6, 15, 'ATGGCTTAA')]
```

## Run the tests

```bash
python -m unittest discover -s tests -v
```

## Roadmap

- [ ] FASTQ parsing
- [x] ORF (open reading frame) finder
- [ ] Hamming distance and simple alignment scoring
- [ ] DNA melting temperature estimate
- [ ] Command-line interface (`seqtoolkit gc file.fasta`)
- [ ] Publish to PyPI

## Contributing

Contributions are welcome — first-time contributors especially! This is a
beginner-friendly project with deliberately small, well-scoped issues.

1. Pick a [**good first issue**](https://github.com/MuhammadArsalanSiddique/seqtoolkit/issues?q=is%3Aissue+is%3Aopen+label%3A%22good+first+issue%22).
2. Comment on it to claim it.
3. Follow [CONTRIBUTING.md](CONTRIBUTING.md) to fork, run the tests, and
   open a pull request.

## License

MIT — see [LICENSE](LICENSE).
