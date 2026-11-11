"""Lab 7 web app, Part 1: restriction digest and simulated gel, printed as a newspaper edition."""

import datetime
import difflib
import html
import os

from flask import Flask, render_template, request

from digest import (COMPLEMENT, DIGESTS, ENZYMES, digest, find_sites, gel_fraction,
                    read_fasta)

HERE = os.path.dirname(os.path.abspath(__file__))
PRESETS = {
    "borna": {
        "label": "Borna disease virus 2, bases 1–3000 (from resources/lab2)",
        "path": os.path.join(HERE, "data", "borna_1_3000.fasta"),
    },
}
MAX_BASES = 20_000          # Part 1 asks for 1000–3000; larger inputs still work but are flagged
MIN_BASES = 1000
CONTEXT = 12                # bases shown on each side of a site in the sticky-end view
SITES_SHOWN = 3             # sites per enzyme shown in detail
PALETTE = ["#7a1f1f", "#1f3d5c", "#4a6b2a", "#8a6d1e", "#5b3a6e", "#2b6b6b", "#9a4b1f", "#3d3d3d"]

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 5 * 1024 * 1024


# ---------- drawing helpers (computed here so the template stays simple) ----------

def label(names):
    return " + ".join(names) if names else "Uncut"


def sticky_view(seq, name, limit=SITES_SHOWN):
    """Top and bottom strands around each site, with the cut and the 4-base overhang marked."""
    site = ENZYMES[name]["site"]
    k = ENZYMES[name]["cut"]
    L = len(site)
    views = []
    for p in find_sites(seq, name)[:limit]:
        lo = max(0, p - CONTEXT)
        hi = min(len(seq), p + L + CONTEXT)
        top_raw = seq[lo:hi]
        bot_raw = top_raw.translate(COMPLEMENT)
        s0, s1 = p - lo, p + L - lo            # site in context coordinates
        cut_top = p + k - lo                    # top strand cut
        cut_bot = p + L - k - lo                # bottom strand cut (same coordinates, other strand)
        o0, o1 = min(cut_top, cut_bot), max(cut_top, cut_bot)   # single-stranded overhang
        views.append({
            "pos": p + 1,
            "top": render_strand(top_raw, s0, s1, o0, o1, cut_top),
            "bot": render_strand(bot_raw, s0, s1, o0, o1, cut_bot),
            "overhang": seq[p + k:p + L - k],
        })
    return views


def render_strand(text, s0, s1, o0, o1, cut):
    """HTML for one strand: site highlighted, overhang shaded, cut shown as a bar."""
    out = []
    for i, ch in enumerate(text):
        if i == cut:
            out.append('<span class="cutbar">|</span>')
        cls = []
        if s0 <= i < s1:
            cls.append("site")
        if o0 <= i < o1:
            cls.append("overhang")
        if cls:
            out.append(f'<span class="{" ".join(cls)}">{html.escape(ch)}</span>')
        else:
            out.append(html.escape(ch))
    if cut == len(text):
        out.append('<span class="cutbar">|</span>')
    return "".join(out)


def map_view(seq, digests_by_enzyme):
    """One row per enzyme with a tick at each cut, scaled to the sequence length."""
    width, left, right = 900, 110, 20
    span = width - left - right
    n = len(seq)
    rows = []
    for row, name in enumerate(ENZYMES):
        y = 52 + row * 62
        rows.append({"name": name, "color": ENZYMES[name]["color"], "y": y,
                     "sites": [{"x": round(left + (p - 1) / n * span, 1), "pos": p}
                               for p in digests_by_enzyme[name]["sites"][name]]})
    return {"width": width, "height": 52 + len(ENZYMES) * 62 + 20, "left": left,
            "span": span, "rows": rows, "n": n}


def gel_view(seq, digests):
    """Gel lanes. Every lane uses the same scale, so equal fragments line up across lanes."""
    lengths = [f["length"] for d in digests for f in d["fragments"]]
    lo = max(1, min(lengths))
    hi = len(seq)
    top, bottom = 70, 420               # px: wells at top, front at bottom
    lane_w, first_x = 84, 120

    def y_of(length):
        return round(top + gel_fraction(length, lo, hi) * (bottom - top), 1)

    lanes = []
    for i, d in enumerate(digests):
        x = first_x + i * lane_w
        bands = []
        for f in d["fragments"]:
            share = f["length"] / len(seq)
            bands.append({"y": y_of(f["length"]),
                          "opacity": round(0.35 + 0.65 * min(1.0, share * 1.5), 2),
                          "length": f["length"]})
        lanes.append({"x": x, "name": d["name"], "enzymes": d["enzymes"], "bands": bands})

    ticks = []
    for mark in [50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 2500, 3000, 5000, 10000, 20000]:
        if lo <= mark <= hi:
            ticks.append({"y": y_of(mark), "label": f"{mark:,}"})
    return {"width": first_x + len(digests) * lane_w + 20, "height": bottom + 50,
            "top": top, "bottom": bottom, "lanes": lanes, "ticks": ticks,
            "wells_y": top - 18, "lane_w": lane_w, "first_x": first_x}


def stacked_view(digests, seq_len):
    """One horizontal bar per digest, split into fragments. Shows how the pieces compare."""
    width = 620
    rows = []
    for d in digests:
        x = 0.0
        segs = []
        frags = sorted(d["fragments"], key=lambda f: -f["length"])
        for i, f in enumerate(frags):
            w = f["length"] / seq_len * width
            segs.append({"x": round(x, 1), "w": round(w, 1), "length": f["length"],
                         "color": PALETTE[i % len(PALETTE)] if d["enzymes"] else "#8c8577"})
            x += w
        rows.append({"name": d["name"], "segs": segs, "count": len(frags)})
    return {"width": width, "rows": rows}


def headline(seq, digests_by_enzyme):
    counts = {n: len(digests_by_enzyme[n]["cuts"]) for n in ENZYMES}
    total_cuts = sum(counts.values())
    if total_cuts == 0:
        return ("No enzyme finds a site", "None of the three recognition sequences occurs in this sequence, "
                "so every enzyme leaves it whole.")
    parts = []
    for n in ENZYMES:
        c = counts[n]
        if c == 0:
            parts.append(f"{n} finds nothing")
        else:
            parts.append(f"{n} cuts {c} time{'s' if c != 1 else ''}")
    return (f"{len(seq):,} bases, {total_cuts} cut{'s' if total_cuts != 1 else ''} in all",
            "; ".join(parts) + ".")


# ---------- input ----------

def load(form, files, errors):
    source = form.get("source", "borna")
    try:
        if source == "upload":
            upload = files.get("fasta")
            if upload is None or not upload.filename:
                errors.append("Choose a FASTA file to upload.")
                return None
            header, seq = read_fasta(upload.read().decode("utf-8", errors="replace"))
            return header, seq
        preset = PRESETS.get(source, PRESETS["borna"])
        with open(preset["path"], encoding="utf-8") as fh:
            return read_fasta(fh.read())
    except ValueError as exc:
        errors.append(f"Could not read the sequence: {exc}.")
        return None


@app.route("/", methods=["GET", "POST"])
def index():
    errors, notes, page = [], [], None
    # POST from the form, or GET with ?run=1&source=borna (so a result can be linked to).
    params = request.form if request.method == "POST" else request.args
    source = params.get("source", "borna")

    if request.method == "POST" or request.args.get("run"):
        loaded = load(params, request.files, errors)
        if loaded:
            header, seq = loaded
            if len(seq) > MAX_BASES:
                errors.append(f"This sequence has {len(seq):,} bases. The page takes up to {MAX_BASES:,}.")
            else:
                if not MIN_BASES <= len(seq) <= 3000:
                    notes.append(f"Part 1 asks for 1,000–3,000 bases. This sequence has {len(seq):,}; "
                                 "the drawing still works.")
                page = build_page(header, seq)

    return render_template(
        "index.html",
        today=datetime.date.today().strftime("%A, %d %B %Y"),
        errors=errors, notes=notes, page=page, source=source,
        presets=PRESETS, enzymes=ENZYMES,
    )


def build_page(header, seq):
    by_enzyme = {n: digest(seq, (n,)) for n in ENZYMES}
    digests = [digest(seq, names) for names in DIGESTS]
    title, dek = headline(seq, by_enzyme)
    return {
        "header": header,
        "length": len(seq),
        "title": title,
        "dek": dek,
        "map": map_view(seq, by_enzyme),
        "sticky": {n: sticky_view(seq, n) for n in ENZYMES},
        "sticky_counts": {n: len(find_sites(seq, n)) for n in ENZYMES},
        "gel": gel_view(seq, digests),
        "stacked": stacked_view(digests, len(seq)),
        "digests": [{"name": d["name"], "count": len(d["fragments"]),
                     "sizes": sorted((f["length"] for f in d["fragments"]), reverse=True),
                     "sites": d["sites"]} for d in digests],
        "enzyme_rows": [{"name": n, "site": ENZYMES[n]["site"], "color": ENZYMES[n]["color"],
                         "cuts": len(by_enzyme[n]["cuts"]),
                         "smallest": min(f["length"] for f in by_enzyme[n]["fragments"]),
                         "largest": max(f["length"] for f in by_enzyme[n]["fragments"]),
                         "positions": [p + 1 for p in by_enzyme[n]["cuts"]]} for n in ENZYMES],
    }



# ---------- Part 2: two genotypes of the same virus ----------

STRAINS = [
    ("LC784054.1", "Hepatitis B virus, genotype C (LC784054.1)", os.path.join(HERE, "data", "LC784054.1.fasta")),
    ("LC519816.1", "Hepatitis B virus, genotype D (LC519816.1)", os.path.join(HERE, "data", "LC519816.1.fasta")),
]


def load_strain(path):
    with open(path, encoding="utf-8") as fh:
        return read_fasta(fh.read())


def align(a, b):
    """Align the two genomes with difflib. Returns a map from A's 0-based positions to B's
    for bases that line up, plus how many bases of A and B have no partner."""
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    mapping, equal = {}, 0
    for tag, i1, i2, j1, _ in sm.get_opcodes():
        if tag == "equal":
            equal += i2 - i1
            for k in range(i2 - i1):
                mapping[i1 + k] = j1 + k
    return mapping, len(a) - equal, len(b) - equal


def site_compare(a, b, mapping, name):
    """Sites of one enzyme in both genotypes. A site counts as shared when the other genome
    has a site starting at the aligned position."""
    pa = find_sites(a, name)
    pb = find_sites(b, name)
    pb_set = set(pb)
    matched_b = set()
    shared, only_a = [], []
    for p in pa:
        q = mapping.get(p)
        if q is not None and q in pb_set:
            shared.append({"a": p + 1, "b": q + 1})
            matched_b.add(q)
        else:
            only_a.append(p + 1)
    only_b = [q + 1 for q in pb if q not in matched_b]
    return {"name": name, "color": ENZYMES[name]["color"], "site": ENZYMES[name]["site"],
            "a": [p + 1 for p in pa], "b": [q + 1 for q in pb],
            "shared": shared, "only_a": only_a, "only_b": only_b}


def gel_pairs(digs_a, digs_b, len_a, len_b):
    """Paired lanes: for each digest, lane A then lane B, on one shared size scale."""
    lengths = [f["length"] for d in digs_a + digs_b for f in d["fragments"]]
    lo = max(1, min(lengths))
    hi = max(len_a, len_b)
    top, bottom = 70, 420
    lane_w, first_x, group_gap = 58, 120, 18
    lanes, x = [], first_x
    for i, (da, db) in enumerate(zip(digs_a, digs_b)):
        for tag, d, total in (("A", da, len_a), ("B", db, len_b)):
            bands = []
            for f in d["fragments"]:
                bands.append({
                    "y": round(top + gel_fraction(f["length"], lo, hi) * (bottom - top), 1),
                    "opacity": round(0.35 + 0.65 * min(1.0, f["length"] / total * 1.5), 2),
                    "length": f["length"],
                })
            lanes.append({"x": x, "tag": tag, "group": i + 1, "name": d["name"],
                          "enzymes": d["enzymes"], "bands": bands})
            x += lane_w
        x += group_gap
    ticks = []
    for mark in [50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 2500, 3000, 5000, 10000]:
        if lo <= mark <= hi:
            ticks.append({"y": round(top + gel_fraction(mark, lo, hi) * (bottom - top), 1),
                          "label": f"{mark:,}"})
    return {"width": x + 10, "height": bottom + 60, "top": top, "bottom": bottom,
            "lanes": lanes, "ticks": ticks, "first_x": first_x, "lane_w": lane_w,
            "groups": len(digs_a)}


@app.route("/part2")
def part2():
    errors = []
    strains = []
    for acc, label_text, path in STRAINS:
        try:
            header, seq = load_strain(path)
            strains.append((acc, label_text, header, seq))
        except (OSError, ValueError) as exc:
            errors.append(f"Could not read {acc}: {exc}")
    page = None
    if len(strains) == 2:
        (acc_a, _, head_a, a), (acc_b, _, head_b, b) = strains
        page = build_part2(acc_a, head_a, a, acc_b, head_b, b)
    return render_template("part2.html", errors=errors, page=page,
                           today=datetime.date.today().strftime("%A, %d %B %Y"),
                           enzymes=ENZYMES)


def build_part2(acc_a, head_a, a, acc_b, head_b, b):
    digs_a = [digest(a, names) for names in DIGESTS]
    digs_b = [digest(b, names) for names in DIGESTS]
    mapping, unmatched_a, unmatched_b = align(a, b)
    identity = round(len(mapping) / max(len(a), len(b)) * 100, 1)
    sites = [site_compare(a, b, mapping, n) for n in ENZYMES]
    changed_sites = sum(len(s["only_a"]) + len(s["only_b"]) for s in sites)
    digests = []
    for da, db, names in zip(digs_a, digs_b, DIGESTS):
        sa = sorted((f["length"] for f in da["fragments"]), reverse=True)
        sb = sorted((f["length"] for f in db["fragments"]), reverse=True)
        digests.append({"name": da["name"], "sizes_a": sa, "sizes_b": sb,
                        "same": sa == sb, "count_a": len(sa), "count_b": len(sb),
                        "enzymes": list(names)})
    if changed_sites == 0:
        title = "Same enzymes, same pattern: no site differs between the genotypes"
        dek = "The genotypes differ in their bases, but none of the cut sites changed."
    else:
        title = f"{changed_sites} site{'s' if changed_sites != 1 else ''} differ between the genotypes"
        dek = "Where a site is gained or lost, the pieces change size and the bands move."
    return {
        "acc_a": acc_a, "acc_b": acc_b, "head_a": head_a, "head_b": head_b,
        "len_a": len(a), "len_b": len(b),
        "identity": identity, "unmatched_a": unmatched_a, "unmatched_b": unmatched_b,
        "title": title, "dek": dek, "changed_sites": changed_sites,
        "sites": sites, "digests": digests,
        "gel": gel_pairs(digs_a, digs_b, len(a), len(b)),
        "stacked_a": stacked_view(digs_a, len(a))["rows"],
        "stacked_b": stacked_view(digs_b, len(b))["rows"],
        "matching_digests": sum(1 for d in digests if d["same"]),
    }


# ---------- Part 3: probability of a motif ----------

@app.route("/part3")
def part3():
    from part3 import GENOMES3, build_part3
    key = request.args.get("genome", "hbv_c")
    if key not in GENOMES3:
        key = "hbv_c"
    info = GENOMES3[key]
    with open(os.path.join(HERE, info["path"]), encoding="utf-8") as fh:
        header, seq = read_fasta(fh.read())
    page = build_part3(header, seq, info["label"])
    return render_template("part3.html", page=page, today=datetime.date.today().strftime("%A, %d %B %Y"),
                           genomes=GENOMES3, key=key, enzymes=ENZYMES)


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=5001, debug=True)
