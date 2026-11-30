"""Performance benchmarking utilities."""

from dataclasses import asdict, dataclass
from time import perf_counter
import tracemalloc
from typing import Callable, Dict, Iterable, List


@dataclass
class BenchmarkResult:
    algorithm: str
    elapsed_seconds: float
    peak_memory_bytes: int
    match_count: int


def benchmark_search(name: str, operation: Callable[[], List[int]]) -> BenchmarkResult:
    tracemalloc.start()
    start = perf_counter()
    positions = operation()
    elapsed = perf_counter() - start
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return BenchmarkResult(name, elapsed, peak, len(positions))
