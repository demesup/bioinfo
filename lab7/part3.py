"""Lab 7 · Part 3: probability of finding a restriction motif in a genome.

For a motif of length k at one starting position:
    uniform model:      p = (1/4)^k                  (all four bases equally likely)
    composition model:  p = product of base frequencies in this genome (the same model
                        that generates random sequences with this genome's base mix)

Over a sequence of N bases there are N - k + 1 starting positions, so the expected number
of sites is lambda = (N - k + 1) * p. Sites are rare and roughly independent, so their count
is close to Poisson, and the chance of at least one site is 1 - exp(-lambda).
"""

import math
import random
import re

from digest import ENZYMES, find_sites, read_fasta

GENOMES3 = {
    "hbv_c": {"label": "Hepatitis B virus, genotype C (LC784054.1)", "path": "data/LC784054.1.fasta"},
    "hbv_d": {"label": "Hepatitis B virus, genotype D (LC519816.1)", "path": "data/LC519816.1.fasta"},
    "borna": {"label": "Borna disease virus 2, bases 1–3000", "path": "data/borna_1_3000.fasta"},
}
TRIALS = 500          # random sequences per enzyme in the Monte Carlo check
SEED = 1


def base_freqs(seq):
    """Frequency of A, C, G, T in the sequence (N and others ignored)."""
    counts = {b: seq.count(b) for b in "ACGT"}
    total = sum(counts.values())
    return {b: counts[b] / total for b in "ACGT"}


def motif_probability(site, freqs):
    p = 1.0
    for base in site:
        p *= freqs[base]
    return p


def analyse(seq, name, freqs):
    site = ENZYMES[name]["site"]
    k = len(site)
    n = len(seq)
    windows = n - k + 1
    p_uniform = 0.25 ** k
    p_comp = motif_probability(site, freqs)
    lam = windows * p_comp
    observed = len(find_sites(seq, name))
    return {
        "name": name, "site": site, "color": ENZYMES[name]["color"], "k": k,
        "p_uniform": p_uniform, "p_comp": p_comp,
        "one_in_uniform": round(1 / p_uniform), "one_in_comp": round(1 / p_comp) if p_comp else None,
        "expected": lam, "observed": observed,
        "p_at_least_one": 1 - math.exp(-lam),
        "observed_spacing": round(windows / observed) if observed else None,
    }


def simulate(seq, names, freqs, trials=TRIALS, seed=SEED):
    """Fraction of random sequences (same length and base mix) that contain each motif."""
    rng = random.Random(seed)
    letters = "ACGT"
    weights = [freqs[b] for b in letters]
    patterns = {n: re.compile(f"(?={ENZYMES[n]['site']})") for n in names}
    hits = {n: 0 for n in names}
    n_bases = len(seq)
    for _ in range(trials):
        s = "".join(rng.choices(letters, weights, k=n_bases))
        for name in names:
            if patterns[name].search(s):
                hits[name] += 1
    return {name: hits[name] / trials for name in names}


def curve_svg(rows, n_bases, width=800, height=300):
    """Probability of at least one site against sequence length (log scale), one line per enzyme."""
    left, right, top, bottom = 56, 50, 20, 40
    plot_w, plot_h = width - left - right, height - top - bottom
    lo, hi = 2.0, 6.0     # 10^2 .. 10^6 bases

    def x_of(exp):
        return left + (exp - lo) / (hi - lo) * plot_w

    def y_of(prob):
        return top + (1 - prob) * plot_h

    lines = []
    for r in rows:
        pts = []
        for i in range(81):
            e = lo + (hi - lo) * i / 80
            length = 10 ** e
            prob = 1 - math.exp(-max(0.0, length - r["k"] + 1) * r["p_comp"])
            pts.append(f"{x_of(e):.1f},{y_of(prob):.1f}")
        lines.append({"name": r["name"], "color": r["color"], "points": " ".join(pts)})

    ticks = []
    for e, label in [(2, "100"), (3, "1,000"), (4, "10,000"), (5, "100,000"), (6, "1,000,000")]:
        ticks.append({"x": round(x_of(e), 1), "label": label})
    yticks = [{"y": round(y_of(v), 1), "label": f"{int(v * 100)}%"} for v in (0, 0.25, 0.5, 0.75, 1.0)]
    marker_x = round(x_of(math.log10(n_bases)), 1)
    return {"width": width, "height": height, "left": left, "top": top,
            "plot_w": plot_w, "plot_h": plot_h, "bottom": top + plot_h,
            "lines": lines, "ticks": ticks, "yticks": yticks, "marker_x": marker_x}


def build_part3(header, seq, genome_label):
    freqs = base_freqs(seq)
    rows = [analyse(seq, n, freqs) for n in ENZYMES]
    sim = simulate(seq, list(ENZYMES), freqs)
    for r in rows:
        r["simulated"] = sim[r["name"]]
    lead = rows[0]    # EcoRI as the example
    return {
        "header": header,
        "genome_label": genome_label,
        "length": len(seq),
        "freqs": freqs,
        "rows": rows,
        "trials": TRIALS,
        "lead_name": lead["name"],
        "headline": f"{lead['name']} turns up about once every {lead['one_in_uniform']:,} bases at random",
        "dek": (f"In this {len(seq):,}-base genome the composition model gives "
                f"{lead['expected']:.2f} expected {lead['name']} sites, so the chance of at least one is "
                f"{lead['p_at_least_one'] * 100:.0f}%. The genome has {lead['observed']} site(s)."),
        "curve": curve_svg(rows, len(seq)),
    }
