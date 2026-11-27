"""Genome scanner: log-likelihood motif scoring over a whole FASTA sequence.

Follows the steps in lab9/task.md, applied to every window of a genome:

  1. Count matrix      n(base, position) from the example motifs.
  2. Frequency matrix  f = n / N   (N = number of examples).
  3. Likelihood table  L(base, position) = ln(f / 0.25), with ln(0) replaced by -20.
  4. Scan              slide a window of the motif length over the sequence and score
                       each window as the sum of L(base, position) over its positions.
                       Windows containing a non-ACGT character (e.g. N) get no score.

Values are cut (truncated) to 2 decimals, never rounded, unless decimals=None is passed.

Usage (command line):
    python scanner.py genome.fasta --motifs examples.txt --threshold 0 --csv scores.csv
    python scanner.py genome.fasta --motifs "ATTCCGAAGTG,TACGCAATCGA,..."
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

BASES = "ACGT"
BACKGROUND = 0.25
NEG_INF = -20.0
DEFAULT_DECIMALS = 2


# ---------------------------------------------------------------- helpers

def cut(x: float, decimals: int | None = DEFAULT_DECIMALS) -> float:
    """Truncate toward zero to `decimals` places. Never rounds up. None keeps the value exact."""
    if decimals is None or x == 0:
        return x if decimals is None else 0.0
    f = 10 ** decimals
    return math.copysign(math.floor(abs(x) * f + 1e-9) / f, x)


def parse_fasta(text: str) -> list[tuple[str, str]]:
    """Return [(header, sequence), ...]. Sequence is upper-cased with whitespace removed."""
    records: list[tuple[str, list[str]]] = []
    name, parts = None, []
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, parts))
            name, parts = line[1:].strip(), []
        else:
            if name is None:
                name = "sequence"
            parts.append(line)
    if name is not None:
        records.append((name, parts))
    return [(n, "".join(p).replace(" ", "").upper()) for n, p in records]


def read_fasta(path: str | Path) -> list[tuple[str, str]]:
    return parse_fasta(Path(path).read_text(encoding="utf-8", errors="replace"))


def parse_examples(text: str) -> list[str]:
    """Examples separated by newlines, commas or spaces. All must have the same length."""
    tokens = [t.strip().upper() for t in text.replace(",", "\n").split() if t.strip()]
    if not tokens:
        raise ValueError("No example sequences given.")
    length = len(tokens[0])
    for t in tokens:
        if not set(t) <= set(BASES):
            raise ValueError(f"Examples may contain only A, C, G, T: {t!r}")
        if len(t) != length:
            raise ValueError(f"All examples must have length {length}; {t!r} has {len(t)}.")
    return tokens


# ------------------------------------------------------- task.md steps 1-3

def count_matrix(examples: list[str]) -> dict[str, list[int]]:
    """Step 1: counts[base][position] over all examples."""
    length = len(examples[0])
    counts = {b: [0] * length for b in BASES}
    for ex in examples:
        for p, b in enumerate(ex):
            counts[b][p] += 1
    return counts


def frequency_matrix(counts: dict[str, list[int]], n_examples: int,
                     decimals: int | None = DEFAULT_DECIMALS) -> dict[str, list[float]]:
    """Step 2: f = n / N, cut to `decimals`."""
    return {b: [cut(c / n_examples, decimals) for c in row] for b, row in counts.items()}


def likelihood_table(freq: dict[str, list[float]],
                     decimals: int | None = DEFAULT_DECIMALS) -> dict[str, list[float]]:
    """Step 3: L = ln(f / 0.25); ln(0) is set to -20."""
    table = {}
    for b, row in freq.items():
        table[b] = [cut(math.log(f / BACKGROUND), decimals) if f > 0 else NEG_INF for f in row]
    return table


# ------------------------------------------------------------- step 4

def scan(seq: str, lk: dict[str, list[float]], width: int) -> list[tuple[int, str, float | None]]:
    """Score every window. Returns [(start, window, score_or_None), ...] with 1-based starts.

    Windows with a character outside ACGT get score None (a gap, not a number)."""
    results = []
    for i in range(len(seq) - width + 1):
        window = seq[i:i + width]
        if any(ch not in lk for ch in window):
            results.append((i + 1, window, None))
            continue
        total = 0.0
        for p, b in enumerate(window):
            total += lk[b][p]
        results.append((i + 1, window, total))
    return results


def top_hits(results, width: int, k: int = 10):
    """Highest-scoring windows, skipping any that overlap an already chosen hit."""
    scored = sorted((r for r in results if r[2] is not None), key=lambda r: -r[2])
    chosen = []
    for r in scored:
        if all(abs(r[0] - c[0]) >= width for c in chosen):
            chosen.append(r)
            if len(chosen) == k:
                break
    return chosen


def run_pipeline(examples: list[str], seq: str, decimals: int | None = DEFAULT_DECIMALS):
    """Run steps 1-4 end to end. Returns a dict with every intermediate table."""
    width = len(examples[0])
    counts = count_matrix(examples)
    freq = frequency_matrix(counts, len(examples), decimals)
    lk = likelihood_table(freq, decimals)
    results = scan(seq.upper(), lk, width)
    return {"width": width, "counts": counts, "freq": freq, "likelihood": lk, "results": results}


# ----------------------------------------------------------------- CLI

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Scan a FASTA genome with a log-likelihood motif model.")
    ap.add_argument("fasta", help="FASTA file to scan")
    ap.add_argument("--motifs", required=True,
                    help="path to a text file of examples, or a comma/space separated list")
    ap.add_argument("--decimals", default=str(DEFAULT_DECIMALS),
                    help="decimals to cut to, or 'exact' for no cutting (default 2)")
    ap.add_argument("--threshold", type=float, default=0.0, help="report windows with score >= threshold")
    ap.add_argument("--top", type=int, default=10, help="number of top hits to print")
    ap.add_argument("--csv", help="write every window (start, window, score) to this CSV file")
    args = ap.parse_args(argv)

    decimals = None if args.decimals == "exact" else int(args.decimals)
    motif_path = Path(args.motifs)
    motif_text = motif_path.read_text(encoding="utf-8") if motif_path.exists() else args.motifs
    examples = parse_examples(motif_text)

    records = read_fasta(args.fasta)
    if not records:
        print("No sequence found in the FASTA file.", file=sys.stderr)
        return 1

    writer = None
    fh = None
    if args.csv:
        fh = open(args.csv, "w", newline="", encoding="utf-8")
        writer = csv.writer(fh)
        writer.writerow(["record", "start", "window", "score"])

    try:
        for name, seq in records:
            out = run_pipeline(examples, seq, decimals)
            res, width = out["results"], out["width"]
            valid = [r for r in res if r[2] is not None]
            above = [r for r in valid if r[2] >= args.threshold]
            print(f"\n== {name}")
            print(f"length {len(seq)}, windows {len(res)}, scored {len(valid)}, "
                  f"unscored (non-ACGT) {len(res) - len(valid)}")
            if valid:
                scores = [r[2] for r in valid]
                print(f"min {min(scores):.2f}  max {max(scores):.2f}  "
                      f"mean {sum(scores) / len(scores):.2f}  >= {args.threshold}: {len(above)}")
            print(f"top {args.top} non-overlapping hits:")
            for start, window, score in top_hits(res, width, args.top):
                print(f"  {start:>8}  {window}  {score:.2f}")
            if writer:
                for start, window, score in res:
                    writer.writerow([name, start, window, "" if score is None else f"{score:.2f}"])
    finally:
        if fh:
            fh.close()
    if args.csv:
        print(f"\nCSV written to {args.csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
