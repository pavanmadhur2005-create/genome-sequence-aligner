import tempfile
import unittest
from pathlib import Path

from genome_aligner.io_utils import read_genome, read_patterns
from genome_aligner.cli import build_parser


class IOTests(unittest.TestCase):
    def test_read_plain_files(self):
        with tempfile.TemporaryDirectory() as directory:
            genome = Path(directory) / "genome.txt"
            patterns = Path(directory) / "patterns.txt"
            genome.write_text("ACGT\nTGCA", encoding="utf-8")
            patterns.write_text("ACGT\nTGCA\n", encoding="utf-8")
            self.assertEqual(read_genome(genome), "ACGTTGCA")
            self.assertEqual(read_patterns(patterns), ["ACGT", "TGCA"])

    def test_read_fasta(self):
        with tempfile.TemporaryDirectory() as directory:
            genome = Path(directory) / "genome.fasta"
            genome.write_text(">chr1\nACGT\n>chr2\nTGCA", encoding="utf-8")
            self.assertEqual(read_genome(genome), "ACGTTGCA")

    def test_cli_parser(self):
        args = build_parser().parse_args(["genome.fa", "patterns.txt", "--algorithm", "hybrid"])
        self.assertEqual(args.algorithm, "hybrid")


if __name__ == "__main__":
    unittest.main()
