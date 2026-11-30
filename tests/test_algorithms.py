import unittest

from genome_aligner.algorithms import BinaryIndexMatcher, BruteForceMatcher, HybridMatcher


class AlgorithmTests(unittest.TestCase):
    def setUp(self):
        self.genome = "ACGTACGTGACCTACGT"
        self.pattern = "ACGT"

    def test_brute_force(self):
        self.assertEqual(BruteForceMatcher().search(self.genome, self.pattern), [0, 4, 13])

    def test_binary_index(self):
        matcher = BinaryIndexMatcher(self.genome)
        self.assertEqual(matcher.search(self.genome, self.pattern), [0, 4, 13])

    def test_hybrid(self):
        matcher = HybridMatcher(block_size=8, seed_length=4)
        self.assertEqual(matcher.search(self.genome, self.pattern), [0, 4, 13])

    def test_no_match(self):
        pattern = "TTTT"
        self.assertEqual(BruteForceMatcher().search(self.genome, pattern), [])
        self.assertEqual(BinaryIndexMatcher(self.genome).search(self.genome, pattern), [])
        self.assertEqual(HybridMatcher(block_size=8).search(self.genome, pattern), [])

    def test_empty_pattern(self):
        self.assertEqual(BruteForceMatcher().search(self.genome, ""), [])
        self.assertEqual(BinaryIndexMatcher(self.genome).search(self.genome, ""), [])
        self.assertEqual(HybridMatcher().search(self.genome, ""), [])


if __name__ == "__main__":
    unittest.main()
