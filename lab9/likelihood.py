"""Log-likelihood (log-odds vs. background 0.25) motif scoring with a sliding window.

Steps (see task.md):
  1. Take the position frequency matrix (n/7 table) for the 11-long motif.
  2. Build the likelihood table: ln(frequency / 0.25).
     ln(0) is undefined, so zero frequencies are replaced with -20.
  3. Slide an 11-long window over the sequence S and score each window
     as the sum of the likelihood values of its bases at each position.
"""

import math

NEG_INF_SUBSTITUTE = -20.0
BACKGROUND = 0.25
WINDOW = 11

# Position frequency matrix, "n/7" table from task.md (rows: bases, columns: positions 1..11)
FREQ = {
    "A": [0.14, 0.29, 0.29, 0.29, 0.00, 0.57, 0.43, 0.29, 0.14, 0.29, 0.29],
    "C": [0.14, 0.14, 0.29, 0.29, 0.57, 0.14, 0.00, 0.00, 0.57, 0.14, 0.14],
    "G": [0.29, 0.29, 0.14, 0.29, 0.00, 0.14, 0.14, 0.57, 0.29, 0.29, 0.43],
    "T": [0.43, 0.29, 0.29, 0.14, 0.43, 0.14, 0.43, 0.14, 0.00, 0.29, 0.14],
}

SEQUENCE = "agtcaatggctaagctaagccatta"


def log_value(freq):
    """ln(freq / 0.25), with ln(0) replaced by -20."""
    if freq == 0:
        return NEG_INF_SUBSTITUTE
    return math.log(freq / BACKGROUND)


def build_likelihood_table(freq):
    return {base: [log_value(f) for f in row] for base, row in freq.items()}


def score_windows(likelihood, seq, width):
    seq = seq.upper()
    scores = []
    for start in range(len(seq) - width + 1):
        window = seq[start:start + width]
        total = sum(likelihood[base][pos] for pos, base in enumerate(window))
        scores.append((start + 1, window, total))
    return scores


def main():
    likelihood = build_likelihood_table(FREQ)

    print("Likelihood table: ln(n/7 / 0.25)")
    print("Base  " + " ".join(f"{p:>7}" for p in range(1, WINDOW + 1)))
    for base in "ACGT":
        print(f"{base:<5} " + " ".join(f"{v:>7.3f}" for v in likelihood[base]))
    print()

    print(f"Sequence: {SEQUENCE.upper()}  (window size {WINDOW})")
    print(f"{'Start':>5}  {'Window':<{WINDOW}}  {'Score':>10}")
    for start, window, score in score_windows(likelihood, SEQUENCE, WINDOW):
        print(f"{start:>5}  {window:<{WINDOW}}  {score:>10.3f}")


if __name__ == "__main__":
    main()
