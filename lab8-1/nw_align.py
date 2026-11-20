"""Needleman–Wunsch global alignment for DNA.

This module is the algorithm only: no input, no output, no web code.
Sequences are plain strings; the scoring scheme is a Scheme object.
"""

from dataclasses import dataclass, field

VALID_BASES = frozenset("ACGT")
GAP = "-"


@dataclass(frozen=True)
class Scheme:
    """Scores for one alignment. Defaults: match +1, mismatch -1, gap -1."""
    match: int = 1
    mismatch: int = -1
    gap: int = -1


class SequenceError(ValueError):
    """Raised when a sequence contains something other than A, C, G or T."""


@dataclass
class Alignment:
    score: int                  # F[n][m], the optimal score
    aligned_a: str              # first sequence with gaps
    aligned_b: str              # second sequence with gaps
    match_line: str             # "|" for identical columns, " " otherwise
    matches: int
    mismatches: int
    gaps: int
    identity: float             # percent of aligned columns that are identical, 1 decimal
    matrix: list = field(repr=False)   # (n+1) x (m+1) DP matrix
    path: list = field(repr=False)     # cells (i, j) visited by the traceback, start to end


def clean_sequence(raw, name="sequence"):
    """Remove whitespace, upper-case the letters, and reject anything that is not A, C, G or T."""
    seq = "".join(raw.split()).upper()
    bad = sorted({c for c in seq if c not in VALID_BASES})
    if bad:
        shown = " ".join(bad)
        raise SequenceError(f"{name} contains characters that are not A, C, G or T: {shown}")
    return seq


def _pair_score(x, y, scheme):
    return scheme.match if x == y else scheme.mismatch


def fill_matrix(a, b, scheme=Scheme()):
    """Fill the (len(a)+1) x (len(b)+1) matrix F with the Needleman–Wunsch recurrence."""
    n, m = len(a), len(b)
    F = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        F[i][0] = i * scheme.gap
    for j in range(1, m + 1):
        F[0][j] = j * scheme.gap
    for i in range(1, n + 1):
        ai = a[i - 1]
        prev, row = F[i - 1], F[i]
        for j in range(1, m + 1):
            diag = prev[j - 1] + _pair_score(ai, b[j - 1], scheme)
            up = prev[j] + scheme.gap
            left = row[j - 1] + scheme.gap
            row[j] = max(diag, up, left)
    return F


def traceback(a, b, F, scheme=Scheme()):
    """Walk from F[n][m] back to F[0][0]. Tie-break order: diagonal, then up, then left.

    Returns (aligned_a, aligned_b, path), where path is the list of visited cells
    from (0, 0) to (n, m).
    """
    i, j = len(a), len(b)
    out_a, out_b = [], []
    path = [(i, j)]
    while i > 0 or j > 0:
        if i > 0 and j > 0 and F[i][j] == F[i - 1][j - 1] + _pair_score(a[i - 1], b[j - 1], scheme):
            out_a.append(a[i - 1])
            out_b.append(b[j - 1])
            i, j = i - 1, j - 1
        elif i > 0 and F[i][j] == F[i - 1][j] + scheme.gap:
            out_a.append(a[i - 1])
            out_b.append(GAP)
            i -= 1
        else:
            out_a.append(GAP)
            out_b.append(b[j - 1])
            j -= 1
        path.append((i, j))
    path.reverse()
    return "".join(reversed(out_a)), "".join(reversed(out_b)), path


def rescore(aligned_a, aligned_b, scheme=Scheme()):
    """Score an alignment column by column. Must equal the DP score for an optimal alignment."""
    total = 0
    for x, y in zip(aligned_a, aligned_b):
        if x == GAP or y == GAP:
            total += scheme.gap
        else:
            total += _pair_score(x, y, scheme)
    return total


def align(s1, s2, scheme=Scheme()):
    """Globally align two DNA sequences. Input is cleaned first (case-insensitive, A/C/G/T only)."""
    a = clean_sequence(s1, "Sequence 1")
    b = clean_sequence(s2, "Sequence 2")
    F = fill_matrix(a, b, scheme)
    aligned_a, aligned_b, path = traceback(a, b, F, scheme)

    match_line = "".join("|" if x == y else " " for x, y in zip(aligned_a, aligned_b))
    matches = match_line.count("|")
    gaps = aligned_a.count(GAP) + aligned_b.count(GAP)
    mismatches = len(aligned_a) - matches - gaps
    columns = len(aligned_a)
    identity = round(100.0 * matches / columns, 1) if columns else 0.0

    return Alignment(
        score=F[len(a)][len(b)],
        aligned_a=aligned_a,
        aligned_b=aligned_b,
        match_line=match_line,
        matches=matches,
        mismatches=mismatches,
        gaps=gaps,
        identity=identity,
        matrix=F,
        path=path,
    )
