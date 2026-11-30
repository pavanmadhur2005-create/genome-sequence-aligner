"""String-search implementations for genome alignment."""

from bisect import bisect_left, bisect_right
from dataclasses import dataclass
from typing import Iterable, List, Sequence


@dataclass(frozen=True)
class SearchResult:
    algorithm: str
    pattern: str
    positions: List[int]

    @property
    def count(self) -> int:
        return len(self.positions)


class BruteForceMatcher:
    """Baseline matcher that compares the pattern at every genome position."""

    name = "brute-force"

    def search(self, genome: str, pattern: str) -> List[int]:
        if not pattern:
            return []
        positions: List[int] = []
        for start in range(0, len(genome) - len(pattern) + 1):
            if genome[start:start + len(pattern)] == pattern:
                positions.append(start)
        return positions


class BinaryIndexMatcher:
    """Matcher based on a sorted index of fixed-length genome substrings."""

    name = "binary-index"

    def __init__(self, genome: str, pattern_length: int | None = None):
        self.genome = genome
        self.pattern_length = pattern_length
        self._keys: List[str] = []
        self._positions: List[int] = []

    def build(self, pattern_length: int) -> None:
        if pattern_length <= 0:
            raise ValueError("pattern_length must be positive")
        self.pattern_length = pattern_length
        self._keys = [self.genome[i:i + pattern_length]
                      for i in range(len(self.genome) - pattern_length + 1)]
        self._positions = list(range(len(self._keys)))
        order = sorted(range(len(self._keys)), key=self._keys.__getitem__)
        self._keys = [self._keys[i] for i in order]
        self._positions = [self._positions[i] for i in order]

    def search(self, genome: str, pattern: str) -> List[int]:
        del genome
        if not pattern:
            return []
        if self.pattern_length != len(pattern):
            self.build(len(pattern))

        left = bisect_left(self._keys, pattern)
        right = bisect_right(self._keys, pattern)
        return sorted(self._positions[left:right])


class HybridMatcher:
    """Hybrid seed-and-verify matcher using quickselect-style candidate ranking."""

    name = "hybrid"

    def __init__(self, block_size: int = 4096, seed_length: int = 12):
        self.block_size = block_size
        self.seed_length = seed_length

    @staticmethod
    def _quickselect(values: List[int], left: int, right: int, target: int) -> int:
        """Select the value at target using in-place Hoare partitioning."""
        while left <= right:
            pivot = values[(left + right) // 2]
            i, j = left, right
            while i <= j:
                while values[i] < pivot:
                    i += 1
                while values[j] > pivot:
                    j -= 1
                if i <= j:
                    values[i], values[j] = values[j], values[i]
                    i += 1
                    j -= 1
            if target <= j:
                right = j
            elif target >= i:
                left = i
            else:
                return values[target]
        return values[target]

    def search(self, genome: str, pattern: str) -> List[int]:
        if not pattern:
            return []

        seed_length = min(self.seed_length, len(pattern))
        seed = pattern[:seed_length]
        overlap = len(pattern) - 1
        blocks: List[tuple[int, int, int]] = []

        for start in range(0, len(genome), self.block_size):
            end = min(len(genome), start + self.block_size + overlap)
            block = genome[start:end]
            count = sum(1 for i in range(len(block) - seed_length + 1)
                        if block[i:i + seed_length] == seed)
            blocks.append((count, start, end))

        # Use selection to rank block scores, but filter at one exact seed hit.
        # This preserves every block that could contain a full pattern match.
        scores = [item[0] for item in blocks]
        if scores:
            self._quickselect(scores.copy(), 0, len(scores) - 1,
                              len(scores) // 2)
        threshold = 1

        positions = set()
        for count, start, end in blocks:
            if count >= threshold:
                block = genome[start:end]
                for offset in range(len(block) - len(pattern) + 1):
                    if block[offset:offset + len(pattern)] == pattern:
                        positions.add(start + offset)
        return sorted(positions)
