import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from benchmark import acc, clean, read_fasta, select_negatives, write_fasta


class BenchmarkHelpersTest(unittest.TestCase):
    def test_accession_normalization(self):
        self.assertEqual(acc("sp|P12345.2/protein description"), "P12345")
        self.assertEqual(acc("PF00001/1-20"), "PF00001")

    def test_clean_removes_alignment_gaps(self):
        self.assertEqual(clean("a-C.d"), "ACD")

    def test_read_fasta_rejects_empty_input(self):
        with TemporaryDirectory() as td:
            path = Path(td) / "empty.fa"
            path.write_text("")
            with self.assertRaises(ValueError):
                read_fasta(path)

    def test_write_and_read_fasta(self):
        with TemporaryDirectory() as td:
            path = Path(td) / "seqs.fa"
            write_fasta(path, [("sp|P1/1-3", "ACD")])
            self.assertEqual(read_fasta(path), [("P1", "ACD")])

    def test_length_matched_negative_selection(self):
        positives = [("p1", "A" * 10), ("p2", "A" * 20)]
        negatives = [("n1", "C" * 9), ("n2", "C" * 19), ("n3", "C" * 100)]
        selected = select_negatives(positives, negatives, 1, __import__("random").Random(0), True)
        self.assertEqual(sorted(len(seq) for _, seq in selected), [9, 19])


if __name__ == "__main__":
    unittest.main()
