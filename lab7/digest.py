"""Lab 7 · Part 1: restriction digest of a DNA sequence and simulated gel.

Three enzymes, each with a palindromic recognition site. The cut is written as G^AATTC,
meaning the top strand is cut after the first base of the site.

Usage:
    python digest.py data/sample_lambda_1_2000.fasta
"""

import argparse
import math
import re

ENZYMES = {
    "EcoRI":   {"site": "GAATTC", "cut": 1, "color": "#a4262c"},   # G^AATTC
    "BamHI":   {"site": "GGATCC", "cut": 1, "color": "#1f4e8c"},   # G^GATCC
    "HindIII": {"site": "AAGCTT", "cut": 1, "color": "#2e6b34"},   # A^AGCTT
}

# Digests shown side by side: uncut, each enzyme alone, every pair, all three together.
DIGESTS = [
    (),
    ("EcoRI",),
    ("BamHI",),
    ("HindIII",),
    ("EcoRI", "BamHI"),
    ("EcoRI", "HindIII"),
    ("BamHI", "HindIII"),
    ("EcoRI", "BamHI", "HindIII"),
]

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def read_fasta(text):
    """(header, sequence) of the first FASTA record. Letters only, upper case."""
    header, parts, started = "", [], False
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if started:
                break
            started = True
            header = line[1:].strip()
            continue
        parts.append(line)
    seq = "".join(c for c in "".join(parts).upper() if c in "ACGTN")
    if not seq:
        raise ValueError("no DNA sequence found in the file")
    return header or "unnamed sequence", seq


def find_sites(seq, enzyme):
    """0-based start of every recognition site. Lookahead so overlapping hits are kept."""
    site = ENZYMES[enzyme]["site"]
    return [m.start() for m in re.finditer(f"(?={site})", seq)]


def cut_points(seq, names):
    """Sorted 0-based positions where the top strand is cut by any of the enzymes in `names`.
    A cut at position p means the new fragment starts at seq[p]."""
    cuts = set()
    for name in names:
        offset = ENZYMES[name]["cut"]
        for start in find_sites(seq, name):
            cuts.add(start + offset)
    return sorted(p for p in cuts if 0 < p < len(seq))


def fragments(seq, cuts):
    """Pieces between the cuts. Start and end are 1-based and inclusive."""
    bounds = [0] + cuts + [len(seq)]
    return [{"start": a + 1, "end": b, "length": b - a} for a, b in zip(bounds, bounds[1:])]


def digest(seq, names):
    cuts = cut_points(seq, names)
    return {
        "name": " + ".join(names) if names else "Uncut",
        "enzymes": list(names),
        "sites": {n: [p + 1 for p in find_sites(seq, n)] for n in names},   # 1-based
        "cuts": cuts,
        "fragments": fragments(seq, cuts),
    }


def gel_fraction(length, lo, hi):
    """Migration from 0 (at the wells, big fragments) to 1 (at the front, small ones).
    Linear in log10(size), so each tenfold change in size moves the band the same distance."""
    if hi <= lo:
        hi = lo * 10
    f = (math.log10(hi) - math.log10(length)) / (math.log10(hi) - math.log10(lo))
    return min(1.0, max(0.0, f))


def main():
    parser = argparse.ArgumentParser(description="Digest a DNA sequence with EcoRI, BamHI and HindIII.")
    parser.add_argument("fasta", help="FASTA file with the sequence")
    args = parser.parse_args()

    with open(args.fasta, encoding="utf-8", errors="replace") as fh:
        header, seq = read_fasta(fh.read())
    print(f"{header}\nlength: {len(seq):,} bases\n")

    for names in DIGESTS:
        d = digest(seq, names)
        sizes = sorted((f["length"] for f in d["fragments"]), reverse=True)
        print(f"{d['name']:<22} {len(sizes):>2} fragments   {', '.join(f'{s:,}' for s in sizes)}")


if __name__ == "__main__":
    main()
