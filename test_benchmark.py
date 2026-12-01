import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

from benchmark import acc, clean, read_fasta, write_fasta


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


if __name__ == "__main__":
    unittest.main()
