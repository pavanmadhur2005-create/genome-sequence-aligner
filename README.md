# Genome Sequence Aligner

A Python CLI that compares three approaches to exact short-DNA pattern matching:

- **Brute force**: baseline comparison at every valid start position.
- **Binary index**: builds and sorts all fixed-length genome substrings, then uses binary search.
- **Hybrid**: ranks fixed genome blocks using a quickselect implementation, filters candidate blocks by seed score, and verifies matches in detail.

## Usage

```powershell
python -m genome_aligner.cli genome.fasta patterns.txt --algorithm all
python -m genome_aligner.cli genome.fasta patterns.txt --algorithm binary-index --json
```

Genome input may be plain text or FASTA. Pattern input may contain one pattern per line or FASTA records.

Algorithm options: `brute-force`, `binary-index`, `hybrid`, or `all`.

## Installation

```powershell
python -m pip install -e .
genome-aligner genome.fasta patterns.txt --algorithm all
```

## Benchmarks

The CLI reports elapsed wall time and peak traced memory per pattern and algorithm. Run `all` to compare implementations. Results vary with CPU, input size, and pattern length.

## Tests

```powershell
python -m unittest discover -s tests -v
```

## Publish to GitHub

1. Create/login to a GitHub account.
2. Open a terminal in this project and authenticate:

   ```powershell
   gh auth login
   ```

3. Create and publish the repository:

   ```powershell
   git add .
   git commit -m "Initial commit"
   gh repo create genome-sequence-aligner --public --source=. --push
   ```

The final command returns a repository URL such as `https://github.com/<username>/genome-sequence-aligner`.
