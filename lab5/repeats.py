"""Exercise 2: find tandem repeats of 6-10 bases with a repeated unit of 3-5 bases (lab 5).

A tandem repeat is a segment of L bases (6 <= L <= 10) made of back-to-back copies of a unit of u bases
(3 <= u <= 5), so L = u * copies with at least 2 copies. Examples: ATGATG (unit ATG, 2 copies),
ATGATGATG (unit ATG, 3 copies), ACGTACGT (unit ACGT, 2 copies), ACGTAACGTA (unit ACGTA, 2 copies).

Every occurrence is reported. Occurrences may overlap. Positions are 1-based starts.
Segments containing N or other non-ACGT letters are skipped.

Usage:
    python repeats.py path/to/sequence.fasta
    python repeats.py --random --seed 3
"""

import argparse

from gel import random_sequence, read_fasta

KMIN, KMAX = 6, 10          # length of the repeated segment
UNIT_MIN, UNIT_MAX = 3, 5   # length of the repeated unit
ACGT = frozenset("ACGT")


def find_repeats(seq, kmin=KMIN, kmax=KMAX, umin=UNIT_MIN, umax=UNIT_MAX):
    """All tandem repeats of kmin..kmax bases with a unit of umin..umax bases.
    Returns a list of dicts: length, unit, copies, segment, positions (1-based starts),
    sorted by length (longest first), then by segment."""
    seq = seq.upper()
    n = len(seq)
    groups = {}
    for unit_len in range(umin, umax + 1):
        for copies in range(2, kmax // unit_len + 1):
            length = unit_len * copies
            if length < kmin:
                continue
            for i in range(n - length + 1):
                window = seq[i:i + length]
                if not ACGT.issuperset(window):
                    continue
                unit = window[:unit_len]
                if unit * copies != window:
                    continue
                group = groups.setdefault(window, {
                    "length": length,
                    "unit": unit,
                    "copies": copies,
                    "segment": window,
                    "positions": [],
                })
                group["positions"].append(i + 1)
    found = list(groups.values())
    found.sort(key=lambda r: (-r["length"], r["segment"]))
    return found


def summarize(repeats, kmin=KMIN, kmax=KMAX):
    """Per segment length: number of distinct repeated segments and total occurrences."""
    rows = {}
    for k in range(kmin, kmax + 1):
        group = [r for r in repeats if r["length"] == k]
        rows[k] = (len(group), sum(len(r["positions"]) for r in group))
    return rows


def main():
    parser = argparse.ArgumentParser(description="Find tandem repeats of 6-10 bases (unit 3-5 bases).")
    parser.add_argument("fasta", nargs="?", help="FASTA file with the NCBI sequence")
    parser.add_argument("--random", action="store_true", help="use a random sequence instead of a file")
    parser.add_argument("--length", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--show", type=int, default=20, help="how many repeats to print")
    args = parser.parse_args()

    if args.random or not args.fasta:
        seq = random_sequence(args.length, args.seed)
        print(f"Random sequence: {len(seq)} bases (seed {args.seed})")
    else:
        seq = read_fasta(args.fasta)
        print(f"Sequence from {args.fasta}: {len(seq)} bases")

    repeats = find_repeats(seq)
    print(f"\n{'length':>6} {'repeated segments':>18} {'occurrences':>12}")
    for k, (distinct, total) in summarize(repeats).items():
        print(f"{k:>6} {distinct:>18} {total:>12}")

    print(f"\nFirst {min(args.show, len(repeats))} of {len(repeats)} repeated segments:")
    print(f"{'segment':<12} {'unit':<6} {'copies':>6}  positions (1-based start)")
    for r in repeats[:args.show]:
        pos = ", ".join(str(p) for p in r["positions"][:12])
        more = " ..." if len(r["positions"]) > 12 else ""
        print(f"{r['segment']:<12} {r['unit']:<6} {r['copies']:>6}  {pos}{more}")


if __name__ == "__main__":
    main()
