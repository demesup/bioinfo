import numpy as np

from codon import CODONS, CodonProfile, codon_index, read_codes
from protein import AMINO_ACIDS, orf_amino_counts


def analyse(path):
    codes, sequence_length, total_windows = read_codes(path)
    index = codon_index(codes)
    counts = np.bincount(index[index < 64], minlength=64)
    valid_windows = int(counts.sum())
    amino, orf_count = orf_amino_counts(codes)

    return CodonProfile(
        name=path.name,
        path=path,
        sequence_length=sequence_length,
        valid_windows=valid_windows,
        skipped_windows=total_windows - valid_windows,
        counts={codon: int(counts[position]) for position, codon in enumerate(CODONS)},
        amino_counts={aa: int(amino[position]) for position, aa in enumerate(AMINO_ACIDS)},
        orf_count=orf_count,
    )
