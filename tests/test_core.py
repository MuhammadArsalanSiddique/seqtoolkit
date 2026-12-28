import unittest
from seqtoolkit import (gc_content, reverse_complement, transcribe, translate,
                        kmer_counts, parse_fasta, format_fasta, find_motif, hamming_distance)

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

if __name__ == "__main__":
    unittest.main()
