import gzip
from dataclasses import dataclass, field
from itertools import product
from pathlib import Path

import numpy as np

BASES = "ACGT"
CODONS = ["".join(codon) for codon in product(BASES, repeat=3)]
FASTA_SUFFIXES = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")
SEPARATOR = np.full(3, 4, dtype=np.uint8)
INVALID_CODON = 64

LOOKUP = np.full(256, 4, dtype=np.uint8)
for _index, _base in enumerate(b"ACGT"):
    LOOKUP[_base] = _index
    LOOKUP[_base + 32] = _index


@dataclass
class CodonProfile:
    name: str
    path: Path
    sequence_length: int
    valid_windows: int
    skipped_windows: int
    counts: dict = field(default_factory=dict)
    amino_counts: dict = field(default_factory=dict)
    orf_count: int = 0

    def frequency(self, codon):
        if self.valid_windows == 0:
            return 0.0
        return self.counts[codon] / self.valid_windows

    def ranked(self):
        return sorted(CODONS, key=lambda codon: (-self.counts[codon], codon))

    def top(self, limit=10):
        return self.ranked()[:limit]

    def to_dict(self):
        return {
            "name": self.name,
            "sequence_length": self.sequence_length,
            "valid_windows": self.valid_windows,
            "skipped_windows": self.skipped_windows,
            "counts": self.counts,
            "amino_counts": self.amino_counts,
            "orf_count": self.orf_count,
        }

    @classmethod
    def from_dict(cls, data, path):
        return cls(path=path, **data)


def open_fasta(path):
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def read_codes(path):
    records = []
    current = []
    header_seen = False

    with open_fasta(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(b">"):
                if current:
                    records.append(np.concatenate(current))
                    current = []
                header_seen = True
                continue
            if not header_seen:
                raise ValueError("the input is not a FASTA file: missing header line")
            current.append(LOOKUP[np.frombuffer(line, dtype=np.uint8)])
    if current:
        records.append(np.concatenate(current))

    records = [record for record in records if record.size]
    if not records:
        raise ValueError("the FASTA file does not contain a sequence")

    parts = []
    for position, record in enumerate(records):
        if position:
            parts.append(SEPARATOR)
        parts.append(record)
    codes = np.concatenate(parts)

    sequence_length = sum(record.size for record in records)
    total_windows = sum(max(record.size - 2, 0) for record in records)
    return codes, sequence_length, total_windows


def codon_index(codes):
    first, second, third = codes[:-2], codes[1:-1], codes[2:]
    index = (first << 4) | (second << 2) | third
    index[(first | second | third) > 3] = INVALID_CODON
    return index


def find_fasta_files(root):
    if not root.is_dir():
        return []

    candidates = sorted(
        path
        for path in root.rglob("*")
        if path.is_file() and path.name.lower().endswith(FASTA_SUFFIXES)
    )

    plain_names = {
        path.name for path in candidates if not path.name.lower().endswith(".gz")
    }

    return [
        path
        for path in candidates
        if not (
            path.name.lower().endswith(".gz")
            and path.name[:-3] in plain_names
        )
    ]
