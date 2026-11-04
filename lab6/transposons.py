"""Transposon generator and inverted-repeat detector (lab 6).

Coordinates: internally 0-based and inclusive. Everything shown to the user
(and returned by generate()/detect()) is 1-based and inclusive.
"""

import argparse
import random
from collections import defaultdict
from dataclasses import dataclass
from typing import Callable

BASES = "ACGT"
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}

DEFAULT_MIN_IR = 12
DEFAULT_MIN_GAP = 15
DEFAULT_MAX_LEN = 400

CAPACITY = 600      # scratch length while a layout is being built
ATTEMPTS = 500      # how many times a layout may be retried


def revcomp(seq):
    return "".join(COMP[c] for c in reversed(seq))


class _Retry(Exception):
    """The layout does not fit or breaks a planting rule; build it again."""


def _random_bases(rng, n):
    return "".join(rng.choice(BASES) for _ in range(n))


def _other_base(rng, base):
    return rng.choice([b for b in BASES if b != base])


def _not_pairing(rng, base):
    """A base that does NOT pair with `base` (so it cannot extend a repeat)."""
    return rng.choice([b for b in BASES if COMP[b] != base])


# ---------------------------------------------------------------------------
# Generator
# ---------------------------------------------------------------------------

class _Layout:
    """A sequence under construction. Planted IR arms are locked."""

    def __init__(self, rng):
        self.rng = rng
        self.seq = [rng.choice(BASES) for _ in range(CAPACITY)]
        self.locked = [False] * CAPACITY
        self.elements = []  # (start, end, ir_len), 0-based inclusive

    def write(self, pos, text):
        if pos < 0 or pos + len(text) > CAPACITY:
            raise _Retry
        for k, base in enumerate(text):
            if self.locked[pos + k]:
                raise _Retry  # two arms would overlap
            self.seq[pos + k] = base
            self.locked[pos + k] = True

    def plant(self, start, span, ir_len):
        """Plant one transposon: left arm, body, reverse-complement right arm."""
        if span < 2 * ir_len:
            raise _Retry
        arm = _random_bases(self.rng, ir_len)
        end = start + span - 1
        self.write(start, arm)
        self.write(end - ir_len + 1, revcomp(arm))
        self.elements.append((start, end, ir_len))
        return end + 1  # first base after the element

    def fix_flanks(self):
        """Change unlocked bases so that the bases just outside each element
        (and just inside its arms) do not pair. Otherwise the repeat would
        extend by chance and the planted coordinates would be ambiguous."""
        seq, locked, rng = self.seq, self.locked, self.rng
        for _ in range(5):
            changed = False
            for start, end, ir in self.elements:
                for p, q in ((start - 1, end + 1), (start + ir, end - ir)):
                    if p < 0 or q >= len(seq) or p >= q:
                        continue
                    if COMP[seq[p]] != seq[q]:
                        continue
                    if not locked[p]:
                        seq[p] = _not_pairing(rng, seq[q])
                    elif not locked[q]:
                        seq[q] = _not_pairing(rng, seq[p])
                    else:
                        continue
                    changed = True
            if not changed:
                break


def _is_clean(seq, element):
    """True if the repeat of `element` stops exactly at its planted edges."""
    start, end, ir = element
    if start - 1 >= 0 and end + 1 < len(seq) and COMP[seq[start - 1]] == seq[end + 1]:
        return False
    x, y = start + ir, end - ir
    return not (x < y and COMP[seq[x]] == seq[y])


# --- block builders: each takes (layout, first base) and returns the first base after the block

def _single(lay, at, ir_len=None, body=None):
    rng = lay.rng
    ir_len = ir_len or rng.randint(12, 14)
    body = rng.randint(20, 60) if body is None else body
    return lay.plant(at, 2 * ir_len + body, ir_len)


def _nest_in(lay, outer, body_lo, body_hi):
    """Plant an element inside `outer` (start, end, ir), away from its arms."""
    rng = lay.rng
    o_start, o_end, o_ir = outer
    ir = rng.randint(12, 14)
    span = 2 * ir + rng.randint(body_lo, body_hi)
    lowest = o_start + o_ir + 5
    highest = o_end - o_ir - 5 - span + 1
    if lowest > highest:
        raise _Retry
    lay.plant(rng.randint(lowest, highest), span, ir)
    return lay.elements[-1]


def _overlap_partner(lay, a):
    """Element B: its left arm sits inside A's body, its right arm past A's end."""
    rng = lay.rng
    a_start, a_end, a_ir = a
    b_ir = rng.randint(12, 14)
    b_lo = a_start + a_ir + 5
    b_hi = a_end - a_ir - b_ir - 20
    if b_lo > b_hi:
        raise _Retry
    b_start = rng.randint(b_lo, b_hi)
    b_end = rng.randint(a_end + b_ir, a_end + b_ir + 25)
    lay.plant(b_start, b_end - b_start + 1, b_ir)
    return lay.elements[-1]


def _overlap_pair(lay, at):
    rng = lay.rng
    a_ir = rng.randint(12, 14)
    lay.plant(at, 2 * a_ir + rng.randint(50, 70), a_ir)
    _overlap_partner(lay, lay.elements[-1])
    return lay.elements[-1][1] + 1


def _nested_pair(lay, at):
    rng = lay.rng
    o_ir = rng.randint(12, 14)
    lay.plant(at, 2 * o_ir + rng.randint(90, 120), o_ir)
    outer = lay.elements[-1]
    _nest_in(lay, outer, 30, 45)
    return outer[1] + 1


def _double_nest(lay, at):
    rng = lay.rng
    o_ir = rng.randint(12, 14)
    lay.plant(at, 2 * o_ir + rng.randint(170, 200), o_ir)
    outer = lay.elements[-1]
    middle = _nest_in(lay, outer, 80, 100)
    _nest_in(lay, middle, 30, 40)
    return outer[1] + 1


def _place(lay, blocks, lead=None, gap=(8, 25)):
    """Put blocks one after another, with a random gap between them."""
    cur = lay.rng.randint(5, 15) if lead is None else lead
    for n, block in enumerate(blocks):
        if n and gap[1] > 0:
            cur += lay.rng.randint(*gap)
        cur = block(lay, cur)
    return cur


def _decoy(lay, at, ir_len, body, mismatch=False):
    """Write an arm pair that is NOT a valid transposon (for negative cases)."""
    arm = _random_bases(lay.rng, ir_len)
    end = at + 2 * ir_len + body - 1
    right = revcomp(arm)
    if mismatch:
        mid = ir_len // 2
        right = right[:mid] + _other_base(lay.rng, right[mid]) + right[mid + 1:]
    lay.write(at, arm)
    lay.write(end - ir_len + 1, right)
    return end + 1


def _b_separate(lay):
    n = lay.rng.choice([3, 4])
    return _place(lay, [_single] * n)


def _b_overlap(lay):
    extra = lay.rng.choice([1, 2])
    return _place(lay, [_overlap_pair] + [_single] * extra)


def _b_nested(lay):
    extra = lay.rng.choice([1, 2])
    return _place(lay, [_nested_pair] + [_single] * extra)


def _b_adjacent(lay):
    return _place(lay, [_single, _single], gap=(0, 0))


def _b_double(lay):
    return _place(lay, [_double_nest])


def _b_end(lay):
    return _place(lay, [_single], lead=lay.rng.randint(160, 300))


def _b_background(lay):
    return lay.rng.randint(5, 15)


def _b_mismatch(lay):
    return _decoy(lay, lay.rng.randint(10, 30), 12, lay.rng.randint(20, 60), mismatch=True)


def _b_too_close(lay):
    return _decoy(lay, lay.rng.randint(10, 30), 12, 8)


def _b_too_long(lay):
    return _decoy(lay, 10, 12, 396)


@dataclass(frozen=True)
class CaseSpec:
    name: str
    group: str            # "required", "positive" or "negative"
    description: str
    lo: int               # allowed sequence length
    hi: int
    build: Callable
    pin_end: bool = False  # sequence ends exactly at the last base of the element


CASES = {
    "C1": CaseSpec("Separate", "required",
                   "3–4 transposons with gaps, none sharing a base.",
                   200, 400, _b_separate),
    "C2": CaseSpec("Overlap (partial)", "required",
                   "Two transposons overlap; one left arm sits inside the other's body. Plus 1–2 separate ones.",
                   200, 400, _b_overlap),
    "C3": CaseSpec("Nested", "required",
                   "One transposon lies inside another's body. Plus 1–2 separate ones.",
                   200, 400, _b_nested),
    "P1": CaseSpec("Adjacent (touching)", "positive",
                   "Two transposons with no gap between them.",
                   200, 400, _b_adjacent),
    "P2": CaseSpec("Double nesting", "positive",
                   "A contains B, and B contains C.",
                   200, 400, _b_double),
    "P3": CaseSpec("Element at sequence end", "positive",
                   "The right arm ends at the last base.",
                   200, 400, _b_end, pin_end=True),
    "N1": CaseSpec("Background only", "negative",
                   "No transposons. Should be undetected.",
                   200, 400, _b_background),
    "N2": CaseSpec("One-base mismatch", "negative",
                   "The right arm has one wrong base in the middle. Should be undetected.",
                   200, 400, _b_mismatch),
    "N3": CaseSpec("Arms too close", "negative",
                   "The loop between the arms is 8 bases (< min_gap). Should be undetected.",
                   200, 400, _b_too_close),
    "N4": CaseSpec("Too long", "negative",
                   "Span 420 is longer than max_len (400). Should be undetected.",
                   420, 440, _b_too_long),
}


def generate(case_id, seed=0):
    """Build the sequence for one case. Returns a dict with the sequence and the planted truth."""
    spec = CASES[case_id]
    for attempt in range(ATTEMPTS):
        rng = random.Random(f"{case_id}:{seed}:{attempt}")
        lay = _Layout(rng)
        try:
            cursor = spec.build(lay)
            length = cursor if spec.pin_end else rng.randint(spec.lo, spec.hi)
            if not spec.lo <= length <= spec.hi or cursor > length:
                continue
            del lay.seq[length:]
            del lay.locked[length:]
            lay.fix_flanks()
            if not all(_is_clean(lay.seq, e) for e in lay.elements):
                continue
        except _Retry:
            continue

        seq = "".join(lay.seq)
        planted = [
            {"start": s + 1, "end": e + 1, "ir_len": r, "ir_seq": seq[s:s + r]}
            for s, e, r in sorted(lay.elements)
        ]
        return {
            "case": case_id,
            "name": spec.name,
            "group": spec.group,
            "description": spec.description,
            "seed": seed,
            "length": length,
            "sequence": seq,
            "planted": planted,
        }
    raise RuntimeError(f"could not build case {case_id} with seed {seed}")


# ---------------------------------------------------------------------------
# Detector
# ---------------------------------------------------------------------------

_ACGT = frozenset(BASES)


def _extend(seq, i, j, k, min_gap, max_len):
    """Given that seq[i:i+k] is the reverse complement of seq[j:j+k],
    grow the pairing outward and inward. Returns (start, end, ir_len) 0-based,
    or None if the loop or the span is out of range. max_len=None means no limit."""
    n = len(seq)
    a, b = i - 1, j + k                     # outward: left of the left arm, right of the right arm
    while a >= 0 and b < n and COMP.get(seq[a]) == seq[b]:
        a -= 1
        b += 1
    x, y = i + k, j - 1                     # inward: through the loop
    while x < y and COMP.get(seq[x]) == seq[y]:
        x += 1
        y -= 1
    loop = y - x + 1
    if loop < min_gap:
        return None
    start, end = a + 1, b - 1
    if max_len is not None and end - start + 1 > max_len:
        return None
    return start, end, x - start


def detect(seq, min_ir=DEFAULT_MIN_IR, min_gap=DEFAULT_MIN_GAP, max_len=DEFAULT_MAX_LEN):
    """Find transposons as pairs of inverted repeats. Returns 1-based inclusive spans.
    Works on any sequence: k-mers containing N or other non-ACGT letters are skipped.
    max_len=None means no upper limit on the element length."""
    seq = seq.upper()
    n, k = len(seq), min_ir
    if n < 2 * k + min_gap:
        return []
    index = defaultdict(list)
    for p in range(n - k + 1):
        kmer = seq[p:p + k]
        if _ACGT.issuperset(kmer):
            index[kmer].append(p)

    found = {}
    for i in range(n - k + 1):
        kmer = seq[i:i + k]
        if not _ACGT.issuperset(kmer):
            continue
        for j in index.get(revcomp(kmer), ()):
            if j - (i + k) < min_gap:      # seed loop is already too short
                continue
            hit = _extend(seq, i, j, k, min_gap, max_len)
            if hit:
                found[hit[:2]] = hit

    return [
        {"start": s + 1, "end": e + 1, "ir_len": r, "ir_seq": seq[s:s + r],
         "length": e - s + 1}
        for s, e, r in sorted(found.values())
    ]


def evaluate(planted, detected):
    """Compare planted and detected spans. A match needs exact start and end."""
    det = {(d["start"], d["end"]): d for d in detected}
    plant = {(p["start"], p["end"]) for p in planted}
    matched = [p for p in planted if (p["start"], p["end"]) in det]
    missed = [p for p in planted if (p["start"], p["end"]) not in det]
    extra = [d for d in detected if (d["start"], d["end"]) not in plant]
    return {
        "matched": matched,
        "missed": missed,
        "extra": extra,
        "ok": not missed and not extra,
    }


def parse_fasta(text):
    """Parse FASTA text into [(name, sequence)]. Text without a '>' line is one record.
    Sequences are upper-cased; whitespace and digits are removed."""
    records, name, parts = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, parts))
            name = line[1:].strip() or f"record {len(records) + 1}"
            parts = []
        else:
            if name is None:
                name = "sequence"
            parts.append(line)
    if name is not None:
        records.append((name, parts))
    cleaned = []
    for name, parts in records:
        seq = "".join(parts).upper()
        seq = "".join(c for c in seq if c.isalpha())
        cleaned.append((name, seq))
    return cleaned


def read_upload(data):
    """Bytes of an uploaded file (plain or gzip) to text."""
    if data[:2] == b"\x1f\x8b":
        import gzip
        data = gzip.decompress(data)
    return data.decode("utf-8", errors="replace")


def to_fasta(record):
    header = (f">{record['case']} {record['name']} seed={record['seed']} "
              f"length={record['length']} planted="
              + ";".join(f"{p['start']}-{p['end']}" for p in record["planted"]))
    seq = record["sequence"]
    lines = [seq[i:i + 60] for i in range(0, len(seq), 60)]
    return "\n".join([header, *lines]) + "\n"


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="Generate and detect transposons.")
    parser.add_argument("--case", default="C1", choices=sorted(CASES))
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--min-ir", type=int, default=DEFAULT_MIN_IR)
    parser.add_argument("--min-gap", type=int, default=DEFAULT_MIN_GAP)
    parser.add_argument("--max-len", type=int, default=DEFAULT_MAX_LEN)
    args = parser.parse_args()

    record = generate(args.case, args.seed)
    found = detect(record["sequence"], args.min_ir, args.min_gap, args.max_len)
    result = evaluate(record["planted"], found)
    print(f"{record['case']} {record['name']} seed={record['seed']} length={record['length']}")
    print("planted :", [(p["start"], p["end"]) for p in record["planted"]])
    print("detected:", [(d["start"], d["end"]) for d in found])
    print("ok" if result["ok"] else f"missed={len(result['missed'])} extra={len(result['extra'])}")


if __name__ == "__main__":
    main()
