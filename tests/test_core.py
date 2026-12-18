import unittest
from seqtoolkit import (base_counts, gc_content, reverse_complement, transcribe, translate,
                        kmer_counts, parse_fasta, find_motif)

class TestSeqToolkit(unittest.TestCase):
    def test_gc(self):
        self.assertEqual(gc_content("ATGC"), 0.5)
        self.assertEqual(gc_content("ggcc"), 1.0)
        self.assertEqual(gc_content("ATAT"), 0.0)
        with self.assertRaises(ValueError): gc_content("")
    def test_base_counts(self):
        self.assertEqual(base_counts("ATGCAT"), {"A": 2, "T": 2, "G": 1, "C": 1})
        self.assertEqual(base_counts("AUGC"), {"A": 1, "U": 1, "G": 1, "C": 1})
        self.assertEqual(base_counts("AAAA"), {"A": 4, "C": 0, "G": 0, "T": 0})
        self.assertEqual(base_counts(""), {"A": 0, "C": 0, "G": 0, "T": 0})
        self.assertEqual(base_counts("atgc"), {"A": 1, "C": 1, "G": 1, "T": 1})
        self.assertEqual(base_counts("ATGN"), {"A": 1, "C": 0, "G": 1, "T": 1, "N": 1})
        with self.assertRaises(ValueError): base_counts("ATX")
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
    def test_motif(self):
        self.assertEqual(find_motif("ATATAT", "ATAT"), [0, 2])
        self.assertEqual(find_motif("ATGC", "TT"), [])
        with self.assertRaises(ValueError): find_motif("ATGC", "")

if __name__ == "__main__":
    unittest.main()
