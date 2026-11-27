"""Generate motif sets for scanning large FASTA files (seeded, reproducible).

Why longer motifs for big genomes: a window of length L matches a fixed pattern
by chance about once every 4**L positions. Keep 4**L well above the genome length N:
    N ~ 1e7   -> L = 16   (4**16 ~ 4e9,  chance rate ~ 0.2 %)
    N ~ 1e8   -> L = 20
    N ~ 1e9   -> L = 24

How each set is made: a random consensus of length L, then each example is the
consensus with every base mutated with probability MUT (20 %). These sets are
generated for exploration and testing; real motifs need real example instances.

Usage:
    python generate_sets.py      # writes motif_sets.json next to this file
"""

import json
import random
from pathlib import Path

BASES = "ACGT"
MUT = 0.20

SETS = [
    {"id": "gen16", "name": "Generated 16 × 10 (genome ~1–10 Mb)", "length": 16, "n": 10, "seed": 16},
    {"id": "gen20", "name": "Generated 20 × 15 (genome ~10–100 Mb)", "length": 20, "n": 15, "seed": 20},
    {"id": "gen24", "name": "Generated 24 × 20 (genome >100 Mb)", "length": 24, "n": 20, "seed": 24},
]


def make_set(spec: dict, mut: float = MUT) -> dict:
    rng = random.Random(spec["seed"])
    consensus = "".join(rng.choice(BASES) for _ in range(spec["length"]))
    examples = []
    for _ in range(spec["n"]):
        row = []
        for base in consensus:
            if rng.random() < mut:
                row.append(rng.choice([b for b in BASES if b != base]))
            else:
                row.append(base)
        examples.append("".join(row))
    return {
        "id": spec["id"],
        "name": spec["name"],
        "text": "\n".join(examples),
        "consensus": consensus,
    }


def generate_all() -> list[dict]:
    return [make_set(s) for s in SETS]


if __name__ == "__main__":
    sets = generate_all()
    out = Path(__file__).with_name("motif_sets.json")
    out.write_text(json.dumps(sets, indent=2, ensure_ascii=False), encoding="utf-8")
    for s in sets:
        print(s["name"], "| consensus", s["consensus"])
        print(s["text"])
        print()
    print(f"written {out}")
