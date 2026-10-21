import random
from pathlib import Path

from flask import Flask, render_template, request

from reassembly import draw_samples, find_genomes, rebuild, read_genome

LAB_ROOT = Path(__file__).resolve().parent
GENOME_DIR = LAB_ROOT / "resources" / "virus_genom"
MAX_COUNT = 4000
CHART_BINS = 120

DEFAULTS = {"count": 2000, "min_len": 100, "max_len": 120, "min_overlap": 30}

app = Flask(__name__)


def read_int(name, default, low, high, label, errors):
    raw = request.args.get(name, "").strip()
    if not raw:
        return default
    try:
        value = int(raw)
    except ValueError:
        errors.append(f"{label} must be a whole number.")
        return default
    if not low <= value <= high:
        errors.append(f"{label} must be between {low} and {high}.")
    return value


def depth_bins(samples, length, bins):
    diff = [0] * (length + 1)
    for sample in samples:
        diff[sample.start] += 1
        diff[sample.end] -= 1
    depth = []
    running = 0
    for position in range(length):
        running += diff[position]
        depth.append(running)

    width = length / bins
    chart = []
    for bin_index in range(bins):
        low = int(bin_index * width)
        high = max(low + 1, int((bin_index + 1) * width))
        chart.append(sum(depth[low:high]) / (high - low))
    return chart


def diagnose(report, samples, length):
    findings = []
    runs = report["uncovered_runs"]
    lead = runs[0][1] if runs and runs[0][0] == 0 else 0
    trail = length - runs[-1][0] if runs and runs[-1][1] == length else 0
    interior = [run for run in runs if run[0] > 0 and run[1] < length]

    if lead or trail:
        mean_len = sum(len(sample.seq) for sample in samples) / len(samples)
        p_first = 1 - (1 - 1 / (length - mean_len + 1)) ** len(samples)
        findings.append((
            "warn",
            "The genome ends are not sampled",
            f"{lead + trail} bases at the two ends are covered by no sample. "
            f"Base 1 is covered only if a sample starts exactly there, which happens "
            f"with probability {p_first:.0%} for this many samples. "
            "The rebuild can only reach the first and last covered bases.",
        ))
    if interior:
        findings.append((
            "warn",
            "Coverage gaps inside the genome",
            f"{len(interior)} gap(s) with no sample at all. Each gap splits the "
            "rebuild into separate contigs, because no overlap can bridge it.",
        ))
    if report["ambiguous_joins"] or report["wrong_joins"]:
        findings.append((
            "bad",
            "Repeats make the overlaps ambiguous",
            f"{report['ambiguous_joins']} sample ends match more than one next sample "
            f"with the same overlap, and {report['wrong_joins']} accepted joins are wrong. "
            "Two copies of the same sequence look identical to the algorithm, so it "
            "cannot tell which copy comes next.",
        ))
    if report["contig_count"] > 1:
        findings.append((
            "warn",
            "The rebuild is split into several contigs",
            f"{report['contig_count']} contigs instead of one. The longest covers "
            f"{report['longest']:,} of {length:,} bases.",
        ))
    return findings


def build_view(name, genome, samples, report, min_overlap, seed):
    length = len(genome)
    comparison = report["comparison"]
    if comparison:
        rebuilt = report["contigs"][0]["seq"]
        comparison = {
            **comparison,
            "original_head": genome[:40],
            "rebuilt_head": rebuilt[:40],
            "original_tail": genome[-40:],
            "rebuilt_tail": rebuilt[-40:],
        }
    return {
        "name": name,
        "seed": seed,
        "report": report,
        "comparison": comparison,
        "findings": diagnose(report, samples, length),
        "samples": [
            {"index": sample.index + 1, "length": len(sample.seq), "seq": sample.seq}
            for sample in samples
        ],
        "chart": depth_bins(samples, length, CHART_BINS),
        "min_overlap": min_overlap,
        "contigs": [
            {
                "number": number,
                "length": contig["length"],
                "samples": contig["samples"],
                "start": None if contig["genome_pos"] < 0 else contig["genome_pos"] + 1,
                "head": contig["seq"][:60],
                "tail": contig["seq"][-60:] if contig["length"] > 60 else "",
            }
            for number, contig in enumerate(report["contigs"], start=1)
        ],
    }


@app.route("/")
def index():
    genomes = {path.name: path for path in find_genomes(GENOME_DIR)}
    errors = []

    selected = request.args.get("genome") or next(iter(genomes), "")
    if selected not in genomes:
        errors.append("Choose one of the genomes in resources/virus_genom.")
        selected = next(iter(genomes), "")

    count = read_int("count", DEFAULTS["count"], 1, MAX_COUNT, "Number of samples", errors)
    min_len = read_int("min_len", DEFAULTS["min_len"], 1, 2000, "Shortest sample", errors)
    max_len = read_int("max_len", DEFAULTS["max_len"], 1, 2000, "Longest sample", errors)
    min_overlap = read_int("min_overlap", DEFAULTS["min_overlap"], 5, 500, "Minimum overlap", errors)

    seed_raw = request.args.get("seed", "").strip()
    seed = None
    if seed_raw:
        try:
            seed = int(seed_raw)
        except ValueError:
            errors.append("Seed must be a whole number.")
    elif not errors:
        seed = random.randrange(1, 10**9)

    view = None
    if not errors and min_len > max_len:
        errors.append("The shortest sample cannot be longer than the longest one.")
    if not errors:
        name, genome = read_genome(genomes[selected])
        if max_len > len(genome):
            errors.append(f"Samples cannot be longer than the genome ({len(genome):,} bases).")
        if min_overlap > min_len:
            errors.append("The minimum overlap must not be longer than the shortest sample.")
        if not errors:
            samples = draw_samples(genome, count, min_len, max_len, seed)
            report = rebuild(genome, samples, min_overlap)
            view = build_view(name, genome, samples, report, min_overlap, seed)

    form = {
        "genome": selected,
        "count": request.args.get("count", DEFAULTS["count"]),
        "min_len": request.args.get("min_len", DEFAULTS["min_len"]),
        "max_len": request.args.get("max_len", DEFAULTS["max_len"]),
        "min_overlap": request.args.get("min_overlap", DEFAULTS["min_overlap"]),
        "seed": seed if seed is not None else "",
    }
    return render_template(
        "index.html",
        genomes=list(genomes),
        form=form,
        errors=errors,
        view=view,
        max_count=MAX_COUNT,
    )


if __name__ == "__main__":
    app.run(debug=True, port=5001)
