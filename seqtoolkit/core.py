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
    """Transcribe DNA to RNA (T -> U).

    >>> transcribe("ATGC")
    'AUGC'
    """
    return _clean(seq).replace("T", "U")

def translate(seq, stop_at_stop=False):
    """Translate a DNA coding sequence to protein (standard genetic code).

    Incomplete trailing codons are ignored. Stop codons are shown as '*'
    unless stop_at_stop is True, in which case translation ends there.

    >>> translate("ATGGCTTAA")
    'MA*'
    >>> translate("ATGGCTTAA", stop_at_stop=True)
    'MA'
    """
    s = _clean(seq).replace("U", "T")
    protein = []
    for i in range(0, len(s) - 2, 3):
        aa = _CODON_TABLE.get(s[i:i+3], "X")
        if aa == "*" and stop_at_stop:
            break
        protein.append(aa)
    return "".join(protein)

def kmer_counts(seq, k):
    """Count overlapping k-mers in a sequence. Returns a dict.

    >>> kmer_counts("ATAT", 2)
    {'AT': 2, 'TA': 1}
    """
    s = _clean(seq)
    if k <= 0:
        raise ValueError("k must be positive")
    if k > len(s):
        return {}
    return dict(Counter(s[i:i+k] for i in range(len(s) - k + 1)))

def parse_fasta(text):
    """Parse FASTA text into a list of (header, sequence) tuples.

    >>> parse_fasta(">seq1\\nATGC\\n>seq2 desc\\nTT\\nAA\\n")
    [('seq1', 'ATGC'), ('seq2 desc', 'TTAA')]
    """
    records, header, chunks = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks).upper()))
            header, chunks = line[1:].strip(), []
        else:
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
    """Return 0-based start positions of motif in seq (overlapping allowed).

    >>> find_motif("ATATAT", "ATAT")
    [0, 2]
    """
    if not motif:
        raise ValueError("motif must not be empty")
    s, m = _clean(seq), _clean(motif)
    if not m:
        raise ValueError("empty motif")
    return [i for i in range(len(s) - len(m) + 1) if s.startswith(m, i)]

def hamming_distance(seq1, seq2):
    """Return the Hamming distance between two equal-length sequences.

    Comparison is case-insensitive. Raises ValueError when the
    sequences have different lengths.

    >>> hamming_distance("ACGT", "AGGT")
    1
    >>> hamming_distance("ACGT", "acgt")
    0
    """
    s1, s2 = _clean(seq1), _clean(seq2)
    if len(s1) != len(s2):
        raise ValueError("sequences must have the same length")
    return sum(1 for a, b in zip(s1, s2) if a != b)

_STOP_CODONS = {"TAA", "TAG", "TGA"}

def find_orfs(seq, min_length=0):
    """Find open reading frames (ORFs) on the forward strand of a DNA sequence.

    An ORF starts with the start codon ATG and ends at the first in-frame
    stop codon (TAA, TAG or TGA). Every ATG is reported, so nested ORFs
    that share a stop codon, and overlapping ORFs in different reading
    frames, all appear in the result.

    Returns a list of (start, end, sequence) tuples, in order of start
    position. ``start`` is the 0-based position of the ATG (as in
    find_motif) and ``end`` is the position just past the stop codon, so
    ``seq[start:end]`` is the ORF sequence. The sequence is uppercase and
    includes both the start and stop codons.

    ``min_length`` is the minimum ORF length in nucleotides, counting the
    start and stop codons; shorter ORFs are omitted. The default of 0
    keeps every complete ORF (the shortest possible is 6: ATG + stop).

    Sequences with no complete ORF return an empty list. Like the other
    functions in this module, bases are not validated: characters other
    than A, C, G and T simply never form a start or stop codon.

    >>> find_orfs("CCATGGCTTAAGG")
    [(2, 11, 'ATGGCTTAA')]
    >>> find_orfs("ATGTAAATGTAG")
    [(0, 6, 'ATGTAA'), (6, 12, 'ATGTAG')]
    >>> find_orfs("ATGGCTTAA", min_length=12)
    []
    >>> find_orfs("ATGGCT")
    []
    """
    if min_length < 0:
        raise ValueError("min_length must not be negative")
    s = _clean(seq)
    orfs = []
    for start in range(len(s) - 2):
        if s[start:start + 3] != "ATG":
            continue
        for pos in range(start + 3, len(s) - 2, 3):
            if s[pos:pos + 3] in _STOP_CODONS:
                end = pos + 3
                if end - start >= min_length:
                    orfs.append((start, end, s[start:end]))
                break
    return orfs
