"""Step 8 check: compare our promoter patterns with PromKappa's saved results.

PromKappa (https://github.com/Gagniuc/PromKappa-2.0-makes-Objective-Digital-Stains) writes results.htm,
one row per promoter with "Average KIC" (mean Kappa IC over windows) and "Average C+G" (mean (C+G)%).
This script recomputes both for each promoter named in results.htm, using window 30 and step 1, the same
settings as PromKappa's defaults, and reports the differences.

Usage:
    python compare_promkappa.py <gene_promoters_complete.fa> <results.htm>

PromKappa's own files are only read here as text; the PromKappa program is not run.
"""

import re
import sys
from collections import defaultdict

import pattern as core

WINDOW = 30
TOLERANCE = 0.01   # both sides are shown to 2 decimals


def gene_name(header: str) -> str:
    """'EP 4783 (+) ABI1_1; range -499 to 100.' -> 'ABI1' (PromKappa's name in results.htm)."""
    token = header.split(";")[0].split()[-1]
    return re.sub(r"_\d+$", "", token)


def read_results(path: str):
    """Rows of results.htm: (gene name, Average KIC, Average C+G)."""
    with open(path, encoding="cp1252", errors="replace") as handle:
        html = handle.read()
    rows = re.findall(
        r"<tr>\s*<td>([^<]+)</td>\s*<td>([-\d.]+)</td>\s*<td>([-\d.]+)</td>", html)
    return [(name.strip(), float(kic), float(cg)) for name, kic, cg in rows]


def main(fasta_path: str, results_path: str):
    with open(fasta_path, encoding="utf-8", errors="replace") as handle:
        records = core.parse_fasta(handle.read())

    by_name = defaultdict(list)
    for header, seq in records:
        if "N" in seq:          # PromKappa skips promoters containing N
            continue
        by_name[gene_name(header)].append(seq)

    rows = read_results(results_path)
    compared, mismatches, worst = 0, [], 0.0
    for name, kic_ref, cg_ref in rows:
        candidates = by_name.get(name, [])
        if not candidates:
            continue
        # a name may occur more than once; accept the record that matches best
        best = None
        for seq in candidates:
            points = core.pattern_points(seq, WINDOW)
            cg_mean, kic_mean = core.pattern_centre(points)
            diff = max(abs(round(cg_mean, 2) - cg_ref), abs(round(kic_mean, 2) - kic_ref))
            if best is None or diff < best[0]:
                best = (diff, cg_mean, kic_mean)
        compared += 1
        worst = max(worst, best[0])
        if best[0] > TOLERANCE:
            mismatches.append((name, kic_ref, best[2], cg_ref, best[1]))

    print(f"PromKappa rows: {len(rows)}; promoters compared: {compared}")
    print(f"Rows within {TOLERANCE} on both values: {compared - len(mismatches)}")
    print(f"Largest difference: {worst:.4f}")
    for name, kic_ref, kic_ours, cg_ref, cg_ours in mismatches[:15]:
        print(f"  {name}: KIC PromKappa {kic_ref} ours {kic_ours:.4f} | "
              f"C+G PromKappa {cg_ref} ours {cg_ours:.4f}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
