"""seqtoolkit - small, dependency-free DNA/RNA sequence utilities."""
from .core import (gc_content, reverse_complement, transcribe, translate,
                   kmer_counts, parse_fasta, format_fasta, find_motif, hamming_distance,
                   find_orfs)
__all__ = ["gc_content","reverse_complement","transcribe","translate",
           "kmer_counts","parse_fasta","format_fasta","find_motif", "hamming_distance",
           "find_orfs"]
__version__ = "0.1.0"
