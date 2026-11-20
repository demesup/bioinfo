"""Lab 8-2 core: (C+G)% and information content of sliding windows, and centres of weight.

No GUI code here. Positions are 1-based everywhere they are reported.
"""

import re
from dataclasses import dataclass
from typing import Optional

ALPHABET = "ACGT"
WINDOW_DEFAULT = 30
TASK_SEQUENCE = "CGGACTGATCTATCT[A(27)]CGTAGCATCTATCGATCTATCTAGCGATCTA"  # J in the task text read as G (see photo)
TASK_CG = 29.27   # value the task says the (C+G)% function must return
TASK_IC = 53.0    # value the task says the information content function must return

_RUN = re.compile(r"\[([ACGT])\((\d+)\)\]")


class SequenceError(ValueError):
    """Raised for input that cannot be analysed. The message is shown to the user."""


def expand_runs(text: str) -> str:
    """Expand the task's notation [X(n)] into n copies of X."""
    return _RUN.sub(lambda m: m.group(1) * int(m.group(2)), text)


def clean_sequence(text: str) -> str:
    """Turn user text into a plain A/C/G/T string.

    FASTA header lines (starting with '>') are dropped, whitespace is removed,
    letters are upper-cased and [X(n)] runs are expanded.
    """
    lines = [ln for ln in text.splitlines() if not ln.lstrip().startswith(">")]
    s = expand_runs("".join("".join(lines).split()).upper())
    if not s:
        raise SequenceError("The sequence is empty.")
    bad = sorted({c for c in s if c not in ALPHABET})
    if bad:
        raise SequenceError(
            "Only A, C, G and T are allowed. Found: " + ", ".join(bad)
        )
    return s


def cg_content(window: str) -> float:
    """(C+G)% of a window: (count of C + count of G) / length × 100."""
    if not window:
        raise SequenceError("Cannot compute (C+G)% of an empty window.")
    gc = sum(1 for c in window if c in "CG")
    return 100.0 * gc / len(window)


def pair_match(a: str, b: str) -> int:
    """f(x_i, x_{u+i}): +1 if the two bases are equal, otherwise 0."""
    return 1 if a == b else 0


def information_content(s: str) -> float:
    """Information content σ(S) = 100 − 100 · (1/(|S|−1)) · Σ_u (Σ_i f(x_i, x_{u+i})) / (|S|−u).

    Sum over lags u = 1 .. |S|−1 and positions i = 1 .. |S|−u.
    Returns a value in [0, 100]: 0 for a single repeated base, 100 when no lag has equal pairs.
    """
    n = len(s)
    if n < 2:
        raise SequenceError("Information content needs at least 2 bases.")
    total = 0.0
    for u in range(1, n):
        # pairs (x_i, x_{u+i}) for i = 1..n-u; zip pairs s[i] with s[i+u]
        matches = sum(1 for a, b in zip(s, s[u:]) if pair_match(a, b))
        total += matches / (n - u)
    return 100.0 - 100.0 * total / (n - 1)


def sliding_windows(s: str, width: int = WINDOW_DEFAULT):
    """All windows of the given width, moving one base at a time.

    Returns a list of (start, window) with start 1-based.
    """
    if width < 2:
        raise SequenceError("Window length must be at least 2.")
    if width > len(s):
        raise SequenceError(f"Window length {width} is longer than the sequence ({len(s)} bases).")
    return [(start + 1, s[start:start + width]) for start in range(len(s) - width + 1)]


def centre_of_weight(s: str) -> Optional[float]:
    """Centre of weight of a pattern: Σ(p_j · w_j) / Σ(w_j), with w_j = 1 for G or C, 0 otherwise.

    p_j is the 1-based position of base j within s. Returns the position of the centre
    (1-based, may be fractional) or None when the pattern has no G or C.
    """
    weights = [1 if c in "GC" else 0 for c in s]
    total = sum(weights)
    if total == 0:
        return None
    return sum((j + 1) * w for j, w in enumerate(weights)) / total


def kappa_ic(window: str) -> float:
    """PromKappa's "Kappa IC" for a window: average percent of equal pairs over all lags.

    This is 100 − σ(window). PromKappa rounds each window value to 2 decimals.
    """
    return 100.0 - information_content(window)


@dataclass
class PatternPoint:
    start: int   # 1-based first base of the window
    cg: float    # (C+G)%
    kic: float   # Kappa IC (= 100 − σ)


def pattern_points(s: str, width: int = WINDOW_DEFAULT):
    """One (C+G%, Kappa IC) point per sliding window: the objective digital stain of S."""
    return [PatternPoint(start, cg_content(w), kappa_ic(w)) for start, w in sliding_windows(s, width)]


def pattern_centre(points):
    """Centre of weight of a pattern: the mean of its points (equal weight per window).

    Returns (mean C+G%, mean Kappa IC), the same centre PromKappa reports as "Average C+G" and "Average KIC".
    """
    if not points:
        raise SequenceError("A pattern needs at least one point.")
    n = len(points)
    return sum(p.cg for p in points) / n, sum(p.kic for p in points) / n


def parse_fasta(text: str):
    """Split FASTA text into (header, sequence) records. Sequences are upper-cased, with no spaces."""
    records = []
    header, chunks = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header, chunks = line[1:].strip(), []
        elif header is not None:
            chunks.append("".join(line.split()).upper())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


@dataclass
class WindowResult:
    start: int                  # 1-based first base of the window in S
    end: int                    # 1-based last base of the window in S
    seq: str
    cg: float                   # (C+G)%
    ic: float                   # information content σ
    centre: Optional[float]     # centre of weight of the window, in S coordinates (1-based)


def analyse(s: str, width: int = WINDOW_DEFAULT):
    """Compute the per-window results for the whole sequence."""
    results = []
    for start, window in sliding_windows(s, width):
        local = centre_of_weight(window)
        results.append(WindowResult(
            start=start,
            end=start + width - 1,
            seq=window,
            cg=cg_content(window),
            ic=information_content(window),
            centre=None if local is None else start - 1 + local,
        ))
    return results
