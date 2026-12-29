import unittest
from seqtoolkit import (gc_content, reverse_complement, transcribe, translate,
                        kmer_counts, parse_fasta, format_fasta, find_motif, hamming_distance,
                        find_orfs)

class TestSeqToolkit(unittest.TestCase):
    def test_gc(self):
        self.assertEqual(gc_content("ATGC"), 0.5)
        self.assertEqual(gc_content("ggcc"), 1.0)
        self.assertEqual(gc_content("ATAT"), 0.0)
        with self.assertRaises(ValueError): gc_content("")
    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ATGC"), "GCAT")
        self.assertEqual(reverse_complement("aaat"), "ATTT")
    def test_transcribe(self):
        self.assertEqual(transcribe("ATGC"), "AUGC")
    def test_translate(self):
        self.assertEqual(translate("ATGGCTTAA"), "MA*")
        self.assertEqual(translate("ATGGCTTAA", stop_at_stop=True), "MA")
        self.assertEqual(translate("ATG"), "M")
        self.assertEqual(translate("AT"), "")
    def test_kmers(self):
        self.assertEqual(kmer_counts("ATAT", 2), {"AT": 2, "TA": 1})
        self.assertEqual(kmer_counts("AT", 5), {})
        with self.assertRaises(ValueError): kmer_counts("ATGC", 0)
    def test_fasta(self):
        text = ">seq1\nATGC\n>seq2 desc\nTT\nAA\n"
        self.assertEqual(parse_fasta(text), [("seq1","ATGC"),("seq2 desc","TTAA")])
        self.assertEqual(parse_fasta(""), [])
    def test_format_fasta(self):
        self.assertEqual(format_fasta([("s1", "ATGC")]), ">s1\nATGC\n")
        self.assertEqual(format_fasta([("s1", "ATGCTT")], line_width=4),
                         ">s1\nATGC\nTT\n")
        records = [("seq1", "ATGC"), ("seq2 desc", "TTAA")]
        self.assertEqual(parse_fasta(format_fasta(records)), records)
        self.assertEqual(format_fasta([]), "")
        with self.assertRaises(ValueError): format_fasta(records, line_width=0)
        with self.assertRaises(ValueError): format_fasta(records, line_width=-1)
    def test_motif(self):
        self.assertEqual(find_motif("ATATAT", "ATAT"), [0, 2])
        self.assertEqual(find_motif("ATGC", "TT"), [])
        with self.assertRaises(ValueError): find_motif("ATGC", "")
    def test_hamming_distance(self):
        self.assertEqual(hamming_distance("ACGT", "ACGT"), 0)
        self.assertEqual(hamming_distance("ACGT", "AGGT"), 1)
        self.assertEqual(hamming_distance("AAAA", "TTTT"), 4)
        self.assertEqual(hamming_distance("ACGT", "acgt"), 0)
        with self.assertRaises(ValueError): hamming_distance("ACG", "ACGT")
    def test_find_orfs(self):
        # Simple ORF: 0-based start, end just past the stop codon.
        self.assertEqual(find_orfs("CCATGGCTTAAGG"), [(2, 11, "ATGGCTTAA")])
        self.assertEqual(find_orfs("ATGTAA"), [(0, 6, "ATGTAA")])
        # All three stop codons.
        self.assertEqual(find_orfs("ATGTAA"), [(0, 6, "ATGTAA")])
        self.assertEqual(find_orfs("ATGTAG"), [(0, 6, "ATGTAG")])
        self.assertEqual(find_orfs("ATGTGA"), [(0, 6, "ATGTGA")])
        # Multiple ORFs, in order of start position.
        self.assertEqual(find_orfs("ATGTAAATGTAG"),
                         [(0, 6, "ATGTAA"), (6, 12, "ATGTAG")])
        # Nested ORFs sharing a stop codon are both reported.
        self.assertEqual(find_orfs("ATGATGTAA"),
                         [(0, 9, "ATGATGTAA"), (3, 9, "ATGTAA")])
        # Case-insensitive, whitespace ignored, sequence returned uppercase.
        self.assertEqual(find_orfs("cc atggct taa gg"), [(2, 11, "ATGGCTTAA")])
    def test_find_orfs_min_length(self):
        # min_length counts nucleotides including start and stop codons.
        self.assertEqual(find_orfs("ATGGCTTAA", min_length=9),
                         [(0, 9, "ATGGCTTAA")])
        self.assertEqual(find_orfs("ATGGCTTAA", min_length=10), [])
        self.assertEqual(find_orfs("ATGTAAATGGCTTAA", min_length=9),
                         [(6, 15, "ATGGCTTAA")])
        with self.assertRaises(ValueError): find_orfs("ATGTAA", min_length=-1)
    def test_find_orfs_no_complete_orf(self):
        self.assertEqual(find_orfs(""), [])
        self.assertEqual(find_orfs("ATGGCT"), [])       # no stop codon
        self.assertEqual(find_orfs("GGCTAA"), [])       # no start codon
        self.assertEqual(find_orfs("ATGTA"), [])        # incomplete stop
        self.assertEqual(find_orfs("ATGATAA"), [])      # stop out of frame
    def test_find_orfs_invalid_input(self):
        with self.assertRaises(TypeError): find_orfs(None)
        # Like the rest of the module, bases are not validated: unknown
        # characters never form a start/stop codon but may sit inside.
        self.assertEqual(find_orfs("ATGXXXTAA"), [(0, 9, "ATGXXXTAA")])

if __name__ == "__main__":
    unittest.main()
