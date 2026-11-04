from pathlib import Path

from flask import Flask, Response, render_template, request

from transposons import (
    CASES,
    DEFAULT_MAX_LEN,
    DEFAULT_MIN_GAP,
    DEFAULT_MIN_IR,
    detect,
    evaluate,
    generate,
    parse_fasta,
    read_upload,
    to_fasta,
)

LAB_ROOT = Path(__file__).resolve().parent
app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 60 * 1024 * 1024   # uploaded file (compressed) size
MAX_BASES = 2_000_000                                  # total bases analysed per upload
MAX_ROWS = 500                                         # detections shown in the table
BINS = 100                                             # resolution of the density strip

DEFAULTS = {"seed": 1, "min_ir": DEFAULT_MIN_IR,
            "min_gap": DEFAULT_MIN_GAP, "max_len": DEFAULT_MAX_LEN}
LIMITS = {"seed": (0, 9999), "min_ir": (6, 20), "min_gap": (0, 100), "max_len": (50, 1000)}
LABELS = {"seed": "Seed", "min_ir": "min_ir", "min_gap": "min_gap", "max_len": "max_len"}
GROUP_TITLES = [("required", "Required: should be detected"), ("positive", "Positive: should be detected"),
                ("negative", "Negative: should be UNDETECTED (controls)")]


def read_int(name, errors):
    raw = request.args.get(name, "").strip()
    if not raw:
        return DEFAULTS[name]
    try:
        value = int(raw)
    except ValueError:
        errors.append(f"{LABELS[name]} must be a whole number.")
        return DEFAULTS[name]
    low, high = LIMITS[name]
    if not low <= value <= high:
        errors.append(f"{LABELS[name]} must be between {low} and {high}.")
        return DEFAULTS[name]
    return value


def read_case(errors):
    raw = request.args.get("case", "C1")
    if raw not in CASES:
        errors.append("Unknown case.")
        return "C1"
    return raw


def assign_lanes(spans):
    """Greedy lane packing: spans that overlap go on different lanes.
    Returns (lane index per span, number of lanes)."""
    lane_end = []                 # last base covered by each lane
    lanes = [0] * len(spans)
    for i in sorted(range(len(spans)), key=lambda k: spans[k]["start"]):
        s = spans[i]
        for li, end in enumerate(lane_end):
            if end < s["start"]:
                lane_end[li] = s["end"]
                lanes[i] = li
                break
        else:
            lane_end.append(s["end"])
            lanes[i] = len(lane_end) - 1
    return lanes, len(lane_end)


def _runs(seq, classes):
    runs = []
    for base, cls in zip(seq, classes):
        if runs and runs[-1][1] == cls:
            runs[-1][0] += base
        else:
            runs.append([base, cls])
    return runs


def seq_rows(seq, detected):
    """One row per detected transposon: the whole sequence with only that element
    highlighted, so overlapping elements are each fully visible."""
    if not detected:
        return [{"label": "No transposon detected", "runs": _runs(seq, ["bg"] * len(seq))}]
    rows = []
    for idx, d in enumerate(detected):
        s, e, r = d["start"] - 1, d["end"] - 1, d["ir_len"]
        classes = ["bg"] * len(seq)
        colour = idx % 4
        for p in range(s, e + 1):
            arm = p < s + r or p > e - r
            classes[p] = f"d{colour}a" if arm else f"d{colour}"
        rows.append({"label": f"Transposon {idx + 1} · {d['start']}–{d['end']}",
                     "runs": _runs(seq, classes)})
    return rows


def bars(spans, length):
    """Spans as percentages of the sequence length, each on its own lane.
    Returns (bars, number of lanes)."""
    lanes, count = assign_lanes(spans)
    out = [
        {"left": (s["start"] - 1) / length * 100,
         "width": (s["end"] - s["start"] + 1) / length * 100,
         "label": f"{s['start']}–{s['end']}",
         "colour": i % 4,
         "lane": lanes[i]}
        for i, s in enumerate(spans)
    ]
    return out, count


def build_case(case_id, seed, min_ir, min_gap, max_len):
    spec = CASES[case_id]
    record = generate(case_id, seed)
    detected = detect(record["sequence"], min_ir, min_gap, max_len)
    result = evaluate(record["planted"], detected)
    length = record["length"]

    # One row per planted transposon, plus one per extra detection.
    rows = []
    for p in record["planted"]:
        hit = next((d for d in detected if (d["start"], d["end"]) == (p["start"], p["end"])), None)
        rows.append({"planted": p, "detected": hit, "status": "found" if hit else "missed"})
    for d in result["extra"]:
        rows.append({"planted": None, "detected": d, "status": "extra"})

    planted_bars, planted_lanes = bars(record["planted"], length)
    detected_bars, detected_lanes = bars(detected, length)
    return {
        "id": case_id,
        "spec": spec,
        "record": record,
        "detected": detected,
        "result": result,
        "ok": result["ok"],
        "rows": rows,
        "seq_rows": seq_rows(record["sequence"], detected),
        "planted_bars": planted_bars,
        "planted_lanes": planted_lanes,
        "detected_bars": detected_bars,
        "detected_lanes": detected_lanes,
    }


@app.route("/")
def index():
    errors = []
    seed = read_int("seed", errors)
    min_ir = read_int("min_ir", errors)
    min_gap = read_int("min_gap", errors)
    max_len = read_int("max_len", errors)

    items = [build_case(cid, seed, min_ir, min_gap, max_len) for cid in CASES]
    groups = [
        (title, [it for it in items if it["spec"].group == group])
        for group, title in GROUP_TITLES
    ]
    passed = sum(1 for it in items if it["ok"])

    return render_template(
        "index.html",
        errors=errors,
        seed=seed,
        min_ir=min_ir,
        min_gap=min_gap,
        max_len=max_len,
        groups=groups,
        items=items,
        passed=passed,
        total=len(items),
        params=f"min_ir={min_ir}, min_gap={min_gap}, max_len={max_len}",
    )


def read_form_int(name, default, low, high, errors, label):
    raw = request.values.get(name, "").strip()
    if not raw:
        return default
    try:
        value = int(raw)
    except ValueError:
        errors.append(f"{label} must be a whole number.")
        return default
    if not low <= value <= high:
        errors.append(f"{label} must be between {low} and {high}.")
        return default
    return value


def snippet(seq, span, ir_len, limit=300):
    """HTML-safe pieces of one element: arms in black, body plain, cut at `limit` bases."""
    start, end = span["start"] - 1, span["end"] - 1
    clipped = end - start + 1 > limit
    shown_end = start + limit if clipped else end + 1
    pieces = []
    for pos in range(start, shown_end):
        arm = pos < start + ir_len or pos > end - ir_len   # left or right arm of the element
        cls = "arm" if arm else "body"
        base = seq[pos]
        if pieces and pieces[-1][1] == cls:
            pieces[-1][0] += base
        else:
            pieces.append([base, cls])
    return pieces, clipped


def analyse_record(name, seq, min_ir, min_gap, max_len):
    hits = detect(seq, min_ir, min_gap, max_len)
    length = len(seq)
    bins = [0] * BINS
    for h in hits:
        first = int((h["start"] - 1) / length * BINS)
        last = int((h["end"] - 1) / length * BINS)
        for b in range(max(0, first), min(BINS - 1, last) + 1):
            bins[b] += 1
    peak = max(bins) if bins else 0
    density = [round(v / peak, 3) if peak else 0 for v in bins]

    rows = []
    for idx, h in enumerate(hits[:MAX_ROWS]):
        pieces, clipped = snippet(seq, h, h["ir_len"])
        rows.append({"n": idx + 1, "hit": h, "pieces": pieces, "clipped": clipped})

    other = sum(1 for c in seq if c not in "ACGT")
    return {
        "name": name,
        "length": length,
        "other": other,
        "count": len(hits),
        "rows": rows,
        "shown": len(rows),
        "density": density,
        "longest": max((h["length"] for h in hits), default=0),
    }


@app.route("/analyze", methods=["GET", "POST"])
def analyze():
    errors = []
    min_ir = read_form_int("min_ir", 10, 6, 30, errors, "min_ir")
    min_gap = read_form_int("min_gap", DEFAULT_MIN_GAP, 0, 200, errors, "min_gap")
    max_len = None
    raw_max = request.values.get("max_len", "").strip()
    if raw_max:
        max_len = read_form_int("max_len", None, 10, 10_000_000, errors, "max_len")

    results, total, file_name = None, 0, None
    if request.method == "POST":
        upload = request.files.get("fasta")
        if upload is None or not upload.filename:
            errors.append("Choose a FASTA file (.fasta, .fa, .fna, or .gz).")
        elif not errors:
            file_name = upload.filename
            text = read_upload(upload.read())
            records = [(n, s) for n, s in parse_fasta(text) if s]
            total = sum(len(s) for _, s in records)
            if not records:
                errors.append("No sequence found in that file.")
            elif total > MAX_BASES:
                errors.append(f"The file has {total:,} bases. The limit is {MAX_BASES:,} per upload, "
                              "because every extra base adds many chance repeats at min_ir 10. "
                              "Split the file or raise min_ir.")
            else:
                results = [analyse_record(n, s, min_ir, min_gap, max_len) for n, s in records]

    return render_template(
        "analyze.html",
        errors=errors,
        min_ir=min_ir,
        min_gap=min_gap,
        max_len="" if max_len is None else max_len,
        results=results,
        total=total,
        file_name=file_name,
        max_bases=MAX_BASES,
        max_rows=MAX_ROWS,
    )


@app.route("/fasta")
def fasta():
    errors = []
    case_id = read_case(errors)
    seed = read_int("seed", errors)
    record = generate(case_id, seed)
    return Response(
        to_fasta(record),
        mimetype="text/plain",
        headers={"Content-Disposition": f"attachment; filename={case_id}_seed{seed}.fasta"},
    )


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=5000, debug=True)
