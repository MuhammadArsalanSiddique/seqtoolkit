"""seqtoolkit - small, dependency-free DNA/RNA sequence utilities."""
from .core import (base_counts, gc_content, reverse_complement, transcribe, translate,
                   kmer_counts, parse_fasta, find_motif)
__all__ = ["base_counts", "gc_content","reverse_complement","transcribe","translate",
           "kmer_counts","parse_fasta","find_motif"]
__version__ = "0.1.0"
