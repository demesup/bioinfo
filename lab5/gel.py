"""Exercise 1: simulate gel electrophoresis of random DNA fragments (lab 5).

Steps (as in task.md):
1. Load a DNA sequence (FASTA from NCBI, 1000-3000 bases), or make a random one with --random.
2. Take 10 random fragments, each 100-3000 bases long.
3. Store them in a list.
4. Simulate migration: short fragments travel far, long ones stay near the wells.

Usage:
    python gel.py path/to/sequence.fasta
    python gel.py --random --seed 3
"""

import argparse
import math
import random

BP_WEIGHT = 650          # average molecular weight of one double-stranded DNA base pair, in daltons
N_FRAGMENTS = 10
FRAG_MIN, FRAG_MAX = 100, 3000
GEL_ROWS = 24            # height of the drawn gel


def read_fasta_text(text):
    """Sequence of the first FASTA record in `text` (letters only, upper case).
    Text without a '>' line is taken as one sequence."""
    parts, started = [], False
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if started:
                break
            started = True
            continue
        parts.append(line)
    seq = "".join(c for c in "".join(parts).upper() if c in "ACGTN")
    if not seq:
        raise ValueError("no DNA sequence found in the file")
    return seq


def read_fasta(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        return read_fasta_text(fh.read())


def random_sequence(length, seed):
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def sample_fragments(seq, rng, n=N_FRAGMENTS, lo=FRAG_MIN, hi=FRAG_MAX):
    """n random fragments. Each has a random length in [lo, hi] (capped by the sequence length)."""
    longest = min(hi, len(seq))
    if longest < lo:
        raise ValueError(f"sequence too short for fragments of {lo}+ bases")
    fragments = []
    for _ in range(n):
        length = rng.randint(lo, longest)
        start = rng.randint(0, len(seq) - length)
        fragments.append({"start": start + 1, "end": start + length, "length": length,
                          "seq": seq[start:start + length]})
    return fragments


def molecular_weight(length):
    return length * BP_WEIGHT


def migration(length, shortest, longest):
    """Fraction of the gel run travelled, from 0 (at the wells) to 1 (at the front).
    Migration is linear in log10(size): short fragments reach 1, long ones stay near 0."""
    if longest == shortest:
        return 1.0
    return (math.log10(longest) - math.log10(length)) / (math.log10(longest) - math.log10(shortest))


def draw_gel(fragments, lane_width=9):
    """ASCII gel: one lane per fragment, a band where it stopped. Wells at the top."""
    lengths = [f["length"] for f in fragments]
    shortest, longest = min(lengths), max(lengths)
    lanes = []
    for f in fragments:
        row = round(migration(f["length"], shortest, longest) * (GEL_ROWS - 1))
        lanes.append(row)

    lines = []
    lines.append("wells  " + "".join("_" * lane_width for _ in fragments))
    for r in range(GEL_ROWS):
        cells = []
        for row in lanes:
            cells.append(" " * (lane_width // 2 - 2) + "=====" + " " * (lane_width - (lane_width // 2 - 2) - 5)
                         if r == row else " " * lane_width)
        lines.append(f"{r:>5}  " + "".join(cells))
    labels = "".join(f"{i + 1:^{lane_width}}" for i in range(len(fragments)))
    sizes = "".join(f"{f['length']:^{lane_width}}" for f in fragments)
    lines.append("lane   " + labels)
    lines.append("bp     " + sizes)
    return "\n".join(lines)


def report(fragments):
    lengths = [f["length"] for f in fragments]
    shortest, longest = min(lengths), max(lengths)
    print(f"{'lane':>4} {'start':>6} {'end':>6} {'bp':>6} {'MW (Da)':>12} {'migration':>10}")
    for i, f in enumerate(fragments, 1):
        m = migration(f["length"], shortest, longest)
        print(f"{i:>4} {f['start']:>6} {f['end']:>6} {f['length']:>6} "
              f"{molecular_weight(f['length']):>12,.0f} {m:>10.2f}")


def main():
    parser = argparse.ArgumentParser(description="Simulate gel electrophoresis of random DNA fragments.")
    parser.add_argument("fasta", nargs="?", help="FASTA file with the NCBI sequence")
    parser.add_argument("--random", action="store_true", help="use a random sequence instead of a file")
    parser.add_argument("--length", type=int, default=2000, help="length of the random sequence")
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()

    if args.random or not args.fasta:
        seq = random_sequence(args.length, args.seed)
        print(f"Random sequence: {len(seq)} bases (seed {args.seed})")
    else:
        seq = read_fasta(args.fasta)
        print(f"Sequence from {args.fasta}: {len(seq)} bases")

    rng = random.Random(args.seed)
    fragments = sample_fragments(seq, rng)
    print()
    report(fragments)
    print()
    print(draw_gel(fragments))
    print("\nShort fragments travel far down the gel; long fragments stay near the wells.")


if __name__ == "__main__":
    main()
