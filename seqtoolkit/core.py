"""Core sequence utilities. Pure Python, no dependencies.

Sequences are plain strings. DNA bases: A, C, G, T (and N for unknown).
RNA bases: A, C, G, U. Functions are case-insensitive and return uppercase.
"""
from collections import Counter

_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")
_CODON_TABLE = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","CTT":"L","CTC":"L","CTA":"L","CTG":"L",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","GTT":"V","GTC":"V","GTA":"V","GTG":"V",
    "TCT":"S","TCC":"S","TCA":"S","TCG":"S","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "ACT":"T","ACC":"T","ACA":"T","ACG":"T","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","CAT":"H","CAC":"H","CAA":"Q","CAG":"Q",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","GAT":"D","GAC":"D","GAA":"E","GAG":"E",
    "TGT":"C","TGC":"C","TGA":"*","TGG":"W","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "AGT":"S","AGC":"S","AGA":"R","AGG":"R","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}

def _clean(seq):
    if not isinstance(seq, str):
        raise TypeError("sequence must be a string")
    return "".join(seq.split()).upper()

def gc_content(seq):
    """Return GC fraction of a DNA/RNA sequence, between 0.0 and 1.0.

    >>> gc_content("ATGC")
    0.5
    >>> gc_content("GGCC")
    1.0
    """
    s = _clean(seq)
    if not s:
        raise ValueError("empty sequence")
    return (s.count("G") + s.count("C")) / len(s)

def reverse_complement(seq):
    """Return the reverse complement of a DNA sequence.

    >>> reverse_complement("ATGC")
    'GCAT'
    """
    return _clean(seq).translate(_COMPLEMENT)[::-1]

def transcribe(seq):
    """Transcribe a DNA sequence to RNA (T becomes U).

    >>> transcribe("ATGC")
    'AUGC'
    """
    return _clean(seq).replace("T", "U")

def translate(seq, stop_at_stop=False):
    """Translate a DNA sequence into a protein sequence.

    Uses the standard genetic code. Stop codons are shown as '*', unknown
    codons as 'X'. Incomplete trailing codons are ignored. If
    stop_at_stop is True, translation stops at the first stop codon.

    >>> translate("ATGGCTTAA")
    'MA*'
    >>> translate("ATGGCTTAA", stop_at_stop=True)
    'MA'
    """
    s = _clean(seq)
    protein = "".join(_CODON_TABLE.get(s[i:i+3], "X")
                      for i in range(0, len(s) - len(s) % 3, 3))
    if stop_at_stop:
        return protein.split("*", 1)[0]
    return protein

def kmer_counts(seq, k):
    """Count k-mers of length k in a sequence.

    >>> kmer_counts("ATAT", 2) == {"AT": 2, "TA": 1}
    True
    """
    if k <= 0:
        raise ValueError("k must be positive")
    s = _clean(seq)
    return dict(Counter(s[i:i+k] for i in range(len(s) - k + 1)))

def parse_fasta(text):
    """Parse FASTA text into a list of (header, sequence) tuples.

    >>> parse_fasta(">s1\nATGC\n>s2 desc\nTTAA\n")
    [('s1', 'ATGC'), ('s2 desc', 'TTAA')]
    """
    records, header, chunks = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header, chunks = line[1:].strip(), []
        elif line:
            chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    return records

def format_fasta(records, line_width=60):
    """Format (header, sequence) records as FASTA text.

    Sequences are wrapped at line_width characters per line.

    >>> format_fasta([("s1", "ATGC")])
    '>s1\nATGC\n'
    >>> format_fasta([("s1", "ATGCTT")], line_width=4)
    '>s1\nATGC\nTT\n'
    >>> format_fasta([])
    ''
    """
    if line_width <= 0:
        raise ValueError("line_width must be positive")
    lines = []
    for header, sequence in records:
        lines.append(f">{header}")
        sequence = _clean(sequence)
        lines.extend(sequence[i:i + line_width]
                     for i in range(0, len(sequence), line_width))
    return "\n".join(lines) + "\n" if lines else ""

def find_motif(seq, motif):
    """Return 0-based positions where motif occurs in seq (overlaps included).

    >>> find_motif("ATATAT", "ATA")
    [0, 2]
    """
    if not motif:
        raise ValueError("motif must not be empty")
    s, m = _clean(seq), _clean(motif)
    positions = []
    start = s.find(m)
    while start != -1:
        positions.append(start)
        start = s.find(m, start + 1)
    return positions
