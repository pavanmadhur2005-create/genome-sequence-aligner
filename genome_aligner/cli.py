"""Command-line interface for the genome sequence aligner."""

import argparse
import json
from pathlib import Path
from typing import Dict, Iterable, List

from .algorithms import BinaryIndexMatcher, BruteForceMatcher, HybridMatcher
from .benchmark import benchmark_search
from .io_utils import read_genome, read_patterns, validate_dna


ALGORITHMS = ("brute-force", "binary-index", "hybrid", "all")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Search DNA patterns in a genome")
    parser.add_argument("genome", help="Genome file (plain sequence or FASTA)")
    parser.add_argument("patterns", help="Pattern file (one pattern per line or FASTA)")
    parser.add_argument("--algorithm", choices=ALGORITHMS, default="all")
    parser.add_argument("--json", action="store_true", help="Emit JSON output")
    parser.add_argument("--block-size", type=int, default=4096,
                        help="Hybrid search block size")
    parser.add_argument("--seed-length", type=int, default=12,
                        help="Hybrid search seed length")
    return parser


def run_algorithm(name: str, genome: str, pattern: str,
                  block_size: int, seed_length: int):
    if name == "brute-force":
        matcher = BruteForceMatcher()
        return benchmark_search(name, lambda: matcher.search(genome, pattern))
    if name == "binary-index":
        matcher = BinaryIndexMatcher(genome)
        return benchmark_search(name, lambda: matcher.search(genome, pattern))
    matcher = HybridMatcher(block_size=block_size, seed_length=seed_length)
    return benchmark_search(name, lambda: matcher.search(genome, pattern))


def main(argv: List[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    genome = read_genome(args.genome)
    patterns = read_patterns(args.patterns)
    validate_dna(genome, "genome")

    names = ["brute-force", "binary-index", "hybrid"] if args.algorithm == "all" else [args.algorithm]
    report: Dict[str, object] = {"genome_length": len(genome), "patterns": []}

    for pattern_index, pattern in enumerate(patterns):
        validate_dna(pattern, f"pattern {pattern_index + 1}")
        pattern_report: Dict[str, object] = {"pattern": pattern, "algorithms": []}
        all_positions: Dict[str, List[int]] = {}

        for name in names:
            result = run_algorithm(name, genome, pattern, args.block_size, args.seed_length)
            matcher_positions = (BruteForceMatcher().search(genome, pattern)
                                 if name == "brute-force"
                                 else BinaryIndexMatcher(genome).search(genome, pattern)
                                 if name == "binary-index"
                                 else HybridMatcher(args.block_size, args.seed_length).search(genome, pattern))
            all_positions[name] = matcher_positions
            pattern_report["algorithms"] = pattern_report.get("algorithms", []) + [{
                "name": name,
                "elapsed_seconds": round(result.elapsed_seconds, 8),
                "peak_memory_bytes": result.peak_memory_bytes,
                "match_count": len(matcher_positions),
                "positions": matcher_positions,
            }]

        reference = all_positions[names[0]]
        pattern_report["matches_match"] = all(len(v) == len(reference)
                                               and all(a == b for a, b in zip(v, reference))
                                               for v in all_positions.values())
        report["patterns"] = report["patterns"] + [pattern_report]

    if args.json:
        print(json.dumps(report, indent=2))
    else:
        print(f"Genome length: {report['genome_length']}")
        for item in report["patterns"]:
            print(f"Pattern: {item['pattern']}")
            for result in item["algorithms"]:
                print(f"  {result['name']}: {result['match_count']} match(es)")
                print(f"    positions: {result['positions']}")
                print(f"    time: {result['elapsed_seconds']:.8f}s")
                print(f"    peak memory: {result['peak_memory_bytes']} bytes")
            print(f"  algorithms agree: {item['matches_match']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
