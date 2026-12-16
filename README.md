# seqtoolkit

![Tests](https://github.com/MuhammadArsalanSiddique/seqtoolkit/actions/workflows/tests.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.9%2B-blue)
![License](https://img.shields.io/badge/license-MIT-green)

Small, dependency-free Python utilities for DNA/RNA sequences — built for
students learning bioinformatics. Pure Python, no installs needed beyond
Python 3.9+.

## Install

```bash
pip install seqtoolkit   # once published to PyPI
# or from source:
git clone https://github.com/MuhammadArsalanSiddique/seqtoolkit.git
cd seqtoolkit && pip install .
```

## Usage

```python
from seqtoolkit import gc_content, reverse_complement, transcribe, translate, kmer_counts, parse_fasta, find_motif, hamming_distance

gc_content("ATGC")                 # 0.5
reverse_complement("ATGC")         # 'GCAT'
transcribe("ATGC")                 # 'AUGC'
translate("ATGGCTTAA")             # 'MA*'
kmer_counts("ATAT", 2)             # {'AT': 2, 'TA': 1}
parse_fasta(">s1\nATGC\n")        # [('s1', 'ATGC')]
find_motif("ATATAT", "ATAT")       # [0, 2]
hamming_distance("ACGT", "AGGT")  # 1
```

## Run tests

```bash
python -m unittest discover -s tests -v
```

## Roadmap

- [ ] FASTQ parsing
- [ ] ORF (open reading frame) finder
- [ ] Hamming distance and simple alignment scoring
- [ ] Command-line interface (`seqtoolkit gc file.fasta`)
- [ ] Publish to PyPI

## Contributing

Contributions welcome — see [CONTRIBUTING.md](CONTRIBUTING.md). Look for
issues labelled **good first issue**.

## License

MIT — see [LICENSE](LICENSE).
