import numpy as np

from codon import CODONS, codon_index

AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
STOP = 20
MIN_CODONS = 100
TCAG_TABLE = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
TCAG_INDEX = {"T": 0, "C": 1, "A": 2, "G": 3}


def amino_index(codon):
    symbol = TCAG_TABLE[16 * TCAG_INDEX[codon[0]] + 4 * TCAG_INDEX[codon[1]] + TCAG_INDEX[codon[2]]]
    return STOP if symbol == "*" else AMINO_ACIDS.index(symbol)


CODON_AMINO = np.array([amino_index(codon) for codon in CODONS] + [STOP], dtype=np.uint8)
START_CODON = CODONS.index("ATG")


def find_orfs(codons):
    stops = np.flatnonzero(CODON_AMINO[codons] == STOP)
    starts = np.flatnonzero(codons == START_CODON)
    if stops.size == 0 or starts.size == 0:
        return np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64)

    stop_after = np.searchsorted(stops, starts)
    first_in_segment = np.ones(starts.size, dtype=bool)
    first_in_segment[1:] = stop_after[1:] != stop_after[:-1]
    closed = first_in_segment & (stop_after < stops.size)

    orf_start = starts[closed]
    orf_end = stops[stop_after[closed]]
    long_enough = (orf_end - orf_start) >= MIN_CODONS
    return orf_start[long_enough], orf_end[long_enough]


def frame_amino_counts(codons):
    starts, ends = find_orfs(codons)
    if starts.size == 0:
        return np.zeros(len(AMINO_ACIDS), dtype=np.int64), 0

    marker = np.zeros(codons.size + 1, dtype=np.int8)
    marker[starts] = 1
    marker[ends] = -1
    inside = np.cumsum(marker, dtype=np.int8)[:-1] > 0
    counts = np.bincount(CODON_AMINO[codons[inside]], minlength=len(AMINO_ACIDS) + 1)
    return counts[: len(AMINO_ACIDS)], int(starts.size)


def reverse_complement(codes):
    return np.where(codes < 4, np.uint8(3) - codes, np.uint8(4))[::-1]


def orf_amino_counts(codes):
    total = np.zeros(len(AMINO_ACIDS), dtype=np.int64)
    orfs = 0
    for strand in (codes, reverse_complement(codes)):
        index = codon_index(strand)
        for frame in range(3):
            counts, found = frame_amino_counts(index[frame::3])
            total += counts
            orfs += found
    return total, orfs
