"use strict";

const DNA = /^[ACGTN]+$/;
const SAMPLE_REFERENCE = `>chr1
ACGTACGTGACCTACGTNNACGT
>chr2
TTAACGTTGCAACGT`;
const SAMPLE_PATTERNS = `ACGT
TTAA
GACC`;

const elements = {
  reference: document.querySelector("#reference"),
  patterns: document.querySelector("#patterns"),
  referenceFile: document.querySelector("#reference-file"),
  patternsFile: document.querySelector("#patterns-file"),
  referenceCount: document.querySelector("#reference-count"),
  patternCount: document.querySelector("#pattern-count"),
  k: document.querySelector("#k-value"),
  coordinateMode: document.querySelector("#coordinate-mode"),
  algorithm: document.querySelector("#algorithm"),
  run: document.querySelector("#run-search"),
  status: document.querySelector("#status"),
  results: document.querySelector("#results-section"),
  summary: document.querySelector("#summary"),
  resultsBody: document.querySelector("#results-body"),
  download: document.querySelector("#download-json"),
};

let latestReport = null;

function parseRecords(source, label, joinPlainLines) {
  const lines = source.split(/\r?\n/);
  const hasHeaders = lines.some((line) => line.trim().startsWith(">"));
  const records = [];
  let current = [];

  for (const rawLine of lines) {
    const line = rawLine.trim();
    if (!line) continue;
    if (line.startsWith(">")) {
      if (current.length) records.push(current.join("").toUpperCase());
      current = [];
    } else {
      current.push(line.replace(/\s+/g, ""));
      if (!hasHeaders && !joinPlainLines) {
        records.push(current.join("").toUpperCase());
        current = [];
      }
    }
  }
  if (current.length) records.push(current.join("").toUpperCase());

  const sequences = hasHeaders || joinPlainLines
    ? (joinPlainLines ? records.join("") : records)
    : records;
  if (!sequences.length || (Array.isArray(sequences) && !sequences.some(Boolean))) {
    throw new Error(`Enter at least one ${label}.`);
  }
  const values = Array.isArray(sequences) ? sequences : [sequences];
  for (const sequence of values) {
    if (!sequence || !DNA.test(sequence)) {
      throw new Error(`${label} contains unsupported characters. Use only A, C, G, T, and N.`);
    }
  }
  return sequences;
}

function parseGenome(source) {
  const records = parseRecords(source, "reference sequence", true);
  return Array.isArray(records) ? records.join("") : records;
}

function parsePatterns(source) {
  return parseRecords(source, "search pattern", false);
}

function bruteForce(genome, pattern) {
  if (!pattern || pattern.length > genome.length) return [];
  const positions = [];
  for (let start = 0; start <= genome.length - pattern.length; start += 1) {
    if (genome.slice(start, start + pattern.length) === pattern) positions.push(start);
  }
  return positions;
}

function compareStrings(left, right) {
  return left < right ? -1 : left > right ? 1 : 0;
}

class KmerIndex {
  constructor(genome, k) {
    if (!Number.isInteger(k) || k < 1) throw new Error("K-mer length must be a positive whole number.");
    this.k = k;
    const entries = [];
    for (let position = 0; position <= genome.length - k; position += 1) {
      entries.push([genome.slice(position, position + k), position]);
    }
    entries.sort((a, b) => compareStrings(a[0], b[0]) || a[1] - b[1]);
    this.keys = entries.map((entry) => entry[0]);
    this.positions = entries.map((entry) => entry[1]);
  }

  lookup(seed) {
    if (seed.length !== this.k) throw new Error("Search seed length does not match the index.");
    let low = 0;
    let high = this.keys.length;
    while (low < high) {
      const middle = (low + high) >>> 1;
      if (compareStrings(this.keys[middle], seed) < 0) low = middle + 1;
      else high = middle;
    }
    const first = low;
    high = this.keys.length;
    while (low < high) {
      const middle = (low + high) >>> 1;
      if (compareStrings(this.keys[middle], seed) <= 0) low = middle + 1;
      else high = middle;
    }
    return this.positions.slice(first, low);
  }
}

function indexedSearch(index, genome, pattern) {
  if (!pattern || pattern.length > genome.length) return [];
  if (pattern.length < index.k) return bruteForce(genome, pattern);
  return index.lookup(pattern.slice(0, index.k))
    .filter((position) => position + pattern.length <= genome.length
      && genome.slice(position, position + pattern.length) === pattern)
    .sort((a, b) => a - b);
}

function quickselect(items, rank) {
  if (!Number.isInteger(rank) || rank < 0 || rank >= items.length) {
    throw new Error("Quickselect rank is outside the candidate range.");
  }
  let left = 0;
  let right = items.length - 1;
  while (left <= right) {
    const pivot = items[(left + right) >>> 1][0];
    let i = left;
    let j = right;
    while (i <= j) {
      while (items[i][0] < pivot) i += 1;
      while (items[j][0] > pivot) j -= 1;
      if (i <= j) {
        [items[i], items[j]] = [items[j], items[i]];
        i += 1;
        j -= 1;
      }
    }
    if (rank <= j) right = j;
    else if (rank >= i) left = i;
    else return items[rank];
  }
  return items[rank];
}

function hybridSearch(index, genome, pattern) {
  if (!pattern || pattern.length > genome.length) return [];
  if (pattern.length < index.k) return bruteForce(genome, pattern);

  const seeds = [];
  for (let offset = 0; offset <= pattern.length - index.k; offset += 1) {
    const seed = pattern.slice(offset, offset + index.k);
    seeds.push([index.lookup(seed).length, offset, seed]);
  }
  const [frequency, offset] = quickselect(
    seeds.map(([count, seedOffset]) => [count, seedOffset]),
    0,
  );
  const seed = pattern.slice(offset, offset + index.k);
  if (frequency === 0) return [];

  const positions = new Set();
  for (const seedPosition of index.lookup(seed)) {
    const start = seedPosition - offset;
    if (start >= 0
      && start + pattern.length <= genome.length
      && genome.slice(start, start + pattern.length) === pattern) {
      positions.add(start);
    }
  }
  return [...positions].sort((a, b) => a - b);
}

const SEARCHES = {
  brute: { label: "Brute force", run: (index, genome, pattern) => bruteForce(genome, pattern) },
  binary: { label: "Binary k-mer index", run: indexedSearch },
  hybrid: { label: "Hybrid rare-seed", run: hybridSearch },
};

function formatTime(seconds) {
  if (seconds < 0.000001) return "<0.001 ms";
  if (seconds < 0.001) return `${(seconds * 1000000).toFixed(1)} µs`;
  return `${(seconds * 1000).toFixed(2)} ms`;
}

function setStatus(message, kind = "") {
  elements.status.textContent = message;
  elements.status.dataset.kind = kind;
}

function addSummary(label, value) {
  const card = document.createElement("div");
  card.className = "summary-card";
  const title = document.createElement("span");
  title.className = "summary-label";
  title.textContent = label;
  const content = document.createElement("strong");
  content.className = "summary-value";
  content.textContent = value;
  card.append(title, content);
  elements.summary.append(card);
}

function renderReport(report) {
  elements.summary.replaceChildren();
  elements.resultsBody.replaceChildren();

  addSummary("Reference length", `${report.reference_length.toLocaleString()} bases`);
  addSummary("Patterns", `${report.patterns.length}`);
  addSummary("K-mer length", `${report.k}`);
  addSummary("Index build", formatTime(report.index_build_seconds));

  for (const result of report.results) {
    const row = document.createElement("tr");
    const cells = [
      result.pattern,
      result.algorithm,
      String(result.matches.length),
      formatTime(result.elapsed_seconds),
      result.correct ? "Yes" : "No",
      result.matches.length
        ? result.matches.join(", ")
        : "No matches",
    ];
    for (let index = 0; index < cells.length; index += 1) {
      const cell = document.createElement(index === 0 ? "th" : "td");
      if (index === 0) {
        cell.scope = "row";
        cell.className = "pattern-cell";
      } else if (index === 2) {
        cell.className = "match-count";
      } else if (index === 4) {
        cell.className = result.correct ? "correct" : "incorrect";
      } else if (index === 5) {
        cell.className = "positions";
      }
      cell.textContent = cells[index];
      row.append(cell);
    }
    elements.resultsBody.append(row);
  }
  elements.results.hidden = false;
}

function updateCounts() {
  try {
    const genome = parseGenome(elements.reference.value);
    elements.referenceCount.textContent = `${genome.length.toLocaleString()} bases`;
  } catch {
    elements.referenceCount.textContent = "0 bases";
  }
  try {
    const patterns = parsePatterns(elements.patterns.value);
    elements.patternCount.textContent = `${patterns.length} pattern${patterns.length === 1 ? "" : "s"}`;
  } catch {
    elements.patternCount.textContent = "0 patterns";
  }
}

function runComparison() {
  elements.run.disabled = true;
  setStatus("Running searches…");
  try {
    const genome = parseGenome(elements.reference.value);
    const patterns = parsePatterns(elements.patterns.value);
    const k = Number(elements.k.value);
    if (!Number.isInteger(k) || k < 1 || k > 64) {
      throw new Error("K-mer length must be a whole number between 1 and 64.");
    }
    const selectedNames = elements.algorithm.value === "all"
      ? Object.keys(SEARCHES)
      : [elements.algorithm.value];
    let index;
    let indexBuildSeconds = 0;
    if (selectedNames.some((name) => name !== "brute")) {
      const buildStart = performance.now();
      index = new KmerIndex(genome, k);
      indexBuildSeconds = (performance.now() - buildStart) / 1000;
    }

    const results = [];
    for (const pattern of patterns) {
      const expected = bruteForce(genome, pattern);
      for (const name of selectedNames) {
        const search = SEARCHES[name];
        const start = performance.now();
        const matches = search.run(index, genome, pattern);
        const elapsed = (performance.now() - start) / 1000;
        results.push({
          pattern,
          algorithm: search.label,
          matches,
          elapsed_seconds: elapsed,
          correct: matches.length === expected.length
            && matches.every((position, indexPosition) => position === expected[indexPosition]),
        });
      }
    }
    latestReport = {
      reference_length: genome.length,
      patterns,
      k,
      index_build_seconds: indexBuildSeconds,
      coordinate_system: elements.coordinateMode.value === "1" ? "1-based" : "0-based",
      results: results.map((result) => ({
        ...result,
        matches: result.matches.map((position) => position
          + (elements.coordinateMode.value === "1" ? 1 : 0)),
      })),
    };
    renderReport(latestReport);
    const allCorrect = results.every((result) => result.correct);
    setStatus(
      allCorrect
        ? `Complete: ${patterns.length} pattern${patterns.length === 1 ? "" : "s"} searched; every selected algorithm agrees with brute force.`
        : "A result differed from brute force. Check the input and settings.",
      allCorrect ? "success" : "error",
    );
    elements.results.scrollIntoView({ behavior: "smooth", block: "start" });
  } catch (error) {
    latestReport = null;
    elements.results.hidden = true;
    setStatus(error instanceof Error ? error.message : "The comparison failed unexpectedly.", "error");
  } finally {
    elements.run.disabled = false;
  }
}

async function loadFile(input, target, label) {
  const file = input.files && input.files[0];
  if (!file) return;
  try {
    target.value = await file.text();
    updateCounts();
    setStatus(`Loaded ${label}: ${file.name}`, "success");
  } catch (error) {
    setStatus(`Could not read the file: ${error instanceof Error ? error.message : String(error)}`, "error");
  }
}

elements.reference.addEventListener("input", updateCounts);
elements.patterns.addEventListener("input", updateCounts);
elements.run.addEventListener("click", runComparison);
elements.referenceFile.addEventListener("change", () => loadFile(elements.referenceFile, elements.reference, "reference"));
elements.patternsFile.addEventListener("change", () => loadFile(elements.patternsFile, elements.patterns, "patterns"));
document.querySelector("#load-sample").addEventListener("click", () => {
  elements.reference.value = SAMPLE_REFERENCE;
  elements.patterns.value = SAMPLE_PATTERNS;
  updateCounts();
  setStatus("Sample sequences loaded. Run the comparison when ready.", "success");
});
elements.download.addEventListener("click", () => {
  if (!latestReport) return;
  const file = new Blob([JSON.stringify(latestReport, null, 2)], { type: "application/json" });
  const url = URL.createObjectURL(file);
  const link = document.createElement("a");
  link.href = url;
  link.download = "genome-aligner-results.json";
  link.click();
  URL.revokeObjectURL(url);
});

elements.reference.value = SAMPLE_REFERENCE;
elements.patterns.value = SAMPLE_PATTERNS;
updateCounts();
