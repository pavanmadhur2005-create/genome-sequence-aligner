"""Input/output helpers for genome and pattern files."""

from pathlib import Path
from typing import Iterable, List


DNA_ALPHABET = frozenset("ACGTNacgtn")


def read_genome(path: str | Path) -> str:
    text = Path(path).read_text(encoding="utf-8")
    if ">" in text:
        parts = []
        for line in text.splitlines():
            line = line.strip()
            if line and not line.startswith(">"):
                parts.append(line)
        text = "".join(parts)
    else:
        text = "".join(text.split())
    return text.upper()


def read_patterns(path: str | Path) -> List[str]:
    text = Path(path).read_text(encoding="utf-8")
    patterns: List[str] = []
    current: List[str] = []

    if ">" in text:
        for line in text.splitlines():
            line = line.strip()
            if line.startswith(">"):
                if current:
                    patterns.append("".join(current).upper())
                    current = []
            elif line:
                current.append(line)
        if current:
            patterns.append("".join(current).upper())
    else:
        patterns = [line.strip().upper() for line in text.splitlines()
                    if line.strip()]

    if not patterns:
        raise ValueError("pattern file contains no patterns")
    return patterns


def validate_dna(sequence: str, label: str = "sequence") -> None:
    invalid = sorted(set(sequence.upper()) - DNA_ALPHABET)
    if invalid:
        raise ValueError(f"{label} contains invalid DNA characters: {''.join(invalid)}")
