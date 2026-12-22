# seqtoolkit

![Tests](https://github.com/MuhammadArsalanSiddique/seqtoolkit/actions/workflows/tests.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.9%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)

**A small, dependency-free Python toolkit for DNA/RNA sequence analysis** — GC content, reverse complement, transcription, translation, k-mer counting, FASTA parsing, and motif search in plain, readable Python.

Built for students learning bioinformatics and computational biology: the whole library is one short module you can read end to end, and it needs nothing beyond Python 3.9+.

## Install

```bash
git clone https://github.com/MuhammadArsalanSiddique/seqtoolkit.git
cd seqtoolkit
```

No installation needed — import it from the repo root, or `pip install -e .`

## Quick start

```python
from seqtoolkit import gc_content, reverse_complement, transcribe, translate, parse_fasta, format_fasta, find_motif

gc_content("ATGC")              # 0.5
reverse_complement("ATGC")      # 'GCAT'
transcribe("ATGC")              # 'AUGC'
translate("ATGGCTTAA")          # 'MA*'
parse_fasta(">s1\nATGC\n")        # [('s1', 'ATGC')]
format_fasta([("s1", "ATGC")])    # '>s1\nATGC\n'
find_motif("ATATAT", "ATA")      # [0, 2]
```

## Features

- **GC content** — `gc_content(seq)`
- **Reverse complement** — `reverse_complement(seq)`
- **Transcription** — `transcribe(seq)`
- **Translation** — `translate(seq, stop_at_stop=False)`
- **k-mer counting** — `kmer_counts(seq, k)`
- **FASTA parsing** — `parse_fasta(text)`
- **FASTA formatting** — `format_fasta(records, line_width=60)`
- **Motif search** — `find_motif(seq, motif)`

## Running tests

```bash
python -m unittest discover -s tests -v
```

## Roadmap

- [x] Core sequence utilities with tests and CI
- [ ] FASTA writing (`format_fasta`) — in progress, see issues
- [ ] ORF finding
- [ ] Melting temperature and primer helpers
- [ ] Command-line interface

## Contributing

Contributions are welcome — especially if you're learning bioinformatics. Pick an open issue (look for `good first issue`), fork the repo, create a branch, and open a pull request. Please add tests for new features and keep the library dependency-free.

## License

MIT — see [LICENSE](LICENSE).
