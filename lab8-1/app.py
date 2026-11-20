"""Lab 8 web app: Needleman–Wunsch global alignment, printed as a newspaper edition."""

import datetime
import os

from flask import Flask, jsonify, render_template, request

from nw_align import GAP, Scheme, SequenceError, align, clean_sequence

HERE = os.path.dirname(os.path.abspath(__file__))
MAX_BASES = 1000            # per sequence; the DP matrix has (n+1)*(m+1) cells
MATRIX_VIEW_MAX = 500       # the interactive matrix is drawn only when both sequences are at most this long
LINE_WIDTH = 60             # bases per printed line of the alignment
SCORE_LIMIT = 10            # |match|, |mismatch| and |gap| may be at most this

PRESETS = {
    "edition": {
        "label": "The edition's pair (task T1)",
        "s1": "ACCGTGAAGCCAATAC",
        "s2": "AGCGTGCAGCCAATAC",
    },
    "deletion": {
        "label": "One deletion (task T4)",
        "s1": "ACGT",
        "s2": "ACT",
    },
    "identical": {
        "label": "Identical sequences (task T2)",
        "s1": "GATTACA",
        "s2": "GATTACA",
    },
    "medium": {
        "label": "Medium: 60 bases vs 62 bases, about 10% changed",
        "s1": "TTTCCTCATGCAATTCAAAACCATGTCCGTAATGTAGGCGAAATAGTAAACCATTTTACG",
        "s2": "TTTTCCTCATGCAATTCAAAACCATGTCCGTGATGTAGGCGGAAATAGTAAAGCATTTTACG",
    },
    "long": {
        "label": "Long: 150 bases vs 150 bases, about 10% changed",
        "s1": "TGGCTAGTGTCACTGCGCACAGTAAACATTATCGCACATTTTTAACGGGTGAGCGGGCATTAACTATCACCAGATGTGATGCGGTTTCCTGCCCAGGCCAACAGCAGGACTTGGTCTGAGGTCGGAAACGTCCCTTAGATTATCGGTCAC",
        "s2": "TGGCTAGTGTCACTGCGCAGAGTAAACATTCTCGCACATTTTTAACGGGTTAGCGGGCCATTCACATCACCAGATGTGATGCGGTTTCCTGCCCAGGCCAGCAGCAGGACTTGGTCTGTGGTCGGAAACGTCCCTGAGATTCTCGGTCAC",
    },
    "very_long": {
        "label": "Very long: 300 bases vs 305 bases, about 10% changed",
        "s1": "GGCCCCCCACGATCAGCAGTTCGGCTTGTGAGGTCTTCGCCGGGTGGTCTCCCGCATTTATACCTTGCTGGCGCCTCAAGGCGCCACCATATGAACGATGGATGAAGGCTTCCGATCCGTCGTCGCGTCGTAGTTAAAAGCTTTGAGTCCAAGCCGGTGAGCAGTTTAGGCAGCCACCATGAGGCACCTCTAAACGTGCGGAGAACAAGAGTCGAAAGTTTTGCCTGAAGGGCCGTCTTGCTTCTTCAATCCAACGATACTAACGCATGCTAACGATGCATCAAGCTGCGCGAGCCCAAC",
        "s2": "GGCCCCCCGCTATCAGCAGTTCGCGCTTGTGAGGTCTTCGCCGGGTCGTCGCCCGCATTTATACCTTGCTGGCGCCTCAAGTCGCCACGATAAGAATGAGGGATTAAGGCTTCCGACCCGTCGTCCCGTCGTAGTTAAAAGCTTTGAGTCCAATGCCGGTGAGCCGTTTCAGGCAGCCCCCATGAGGCCTCTCTAAACGTGCGGAGAACAAGAGTCGGAAGTTTTGCCTGAGGGGCCGTCTTGCCTTTCTAATTCCCAACGATACTACCGCCTGCTTACGAGGCATCAAACTGCGCGAGCTCAAC",
    },
}

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 1 * 1024 * 1024


# ---------- input helpers ----------

def strip_fasta(text):
    """Accept plain sequence text or FASTA: drop '>' header lines, keep the rest."""
    lines = [ln for ln in text.splitlines() if not ln.startswith(">")]
    return "".join(lines)


def read_field(name):
    """Sequence from a textarea, or from an uploaded file if one was chosen (the file wins)."""
    upload = request.files.get(name + "_file")
    if upload and upload.filename:
        return strip_fasta(upload.read().decode("utf-8", errors="replace"))
    return strip_fasta(request.form.get(name, ""))


def read_scheme(form):
    """Parse match, mismatch and gap from a form-like mapping. Raises ValueError with a message."""
    labels = {"match": "Match score", "mismatch": "Mismatch score", "gap": "Gap score"}
    defaults = {"match": 1, "mismatch": -1, "gap": -1}
    values = {}
    for key in defaults:
        raw = str(form.get(key, defaults[key])).strip()
        try:
            value = int(raw)
        except ValueError:
            raise ValueError(f"{labels[key]} must be a whole number, not “{raw}”.")
        if abs(value) > SCORE_LIMIT:
            raise ValueError(f"{labels[key]} must be between −{SCORE_LIMIT} and +{SCORE_LIMIT}.")
        values[key] = value
    return Scheme(**values)


def check_lengths(a, b):
    if not a and not b:
        raise ValueError("Both sequences are empty. Paste or upload at least one sequence.")
    for name, seq in (("Sequence 1", a), ("Sequence 2", b)):
        if len(seq) > MAX_BASES:
            raise ValueError(f"{name} has {len(seq)} bases. The limit is {MAX_BASES} per sequence, "
                             "because the matrix grows with the product of the two lengths.")


# ---------- drawing helpers (computed here so the template stays simple) ----------

def headline(identity, score):
    if identity >= 90:
        return "Near-Identical Twins", "The two sequences agree almost everywhere; only a handful of letters differ."
    if identity >= 60:
        return "Close Relatives Show Their Differences", "Most positions line up, with mismatches and gaps where the sequences diverge."
    if identity >= 30:
        return "Distant Cousins Need Plenty of Gaps", "Only part of the sequences match, and gaps carry much of the alignment."
    return "Strangers at First Sight", "Little in common once the best alignment is found."


def blocks(result):
    """Split the alignment into printed lines of LINE_WIDTH columns, with base positions."""
    out = []
    pos_a = pos_b = 0
    a, b, line = result.aligned_a, result.aligned_b, result.match_line
    for start in range(0, len(a), LINE_WIDTH):
        ca = a[start:start + LINE_WIDTH]
        cb = b[start:start + LINE_WIDTH]
        cl = line[start:start + LINE_WIDTH]
        used_a = len(ca) - ca.count(GAP)
        used_b = len(cb) - cb.count(GAP)
        out.append({
            "top": ca, "mid": cl, "bottom": cb,
            "from_a": pos_a + 1 if used_a else None, "to_a": pos_a + used_a,
            "from_b": pos_b + 1 if used_b else None, "to_b": pos_b + used_b,
        })
        pos_a += used_a
        pos_b += used_b
    return out


def matrix_view(result, a, b):
    """Data for the canvas heatmap in static/matrix.js: flat values, the traceback path, and the sequences."""
    flat = [v for row in result.matrix for v in row]
    return {
        "rows": len(result.matrix),
        "cols": len(result.matrix[0]),
        "values": flat,
        "path": [[i, j] for i, j in result.path],
        "a": a,
        "b": b,
        "min": min(flat),
        "max": max(flat),
    }


def plain_alignment(result, scheme):
    """The alignment as plain text, for copying and for the .txt download."""
    header = (f"Needleman–Wunsch global alignment · score {result.score} · identity {result.identity}% · "
              f"match {scheme.match}, mismatch {scheme.mismatch}, gap {scheme.gap}")
    chunks = []
    for start in range(0, len(result.aligned_a), LINE_WIDTH):
        chunks.append("\n".join([
            result.aligned_a[start:start + LINE_WIDTH],
            result.match_line[start:start + LINE_WIDTH],
            result.aligned_b[start:start + LINE_WIDTH],
        ]))
    return header + "\n\n" + "\n\n".join(chunks) + "\n"


def build_edition(a, b, scheme, result):
    title, dek = headline(result.identity, result.score)
    show_matrix = len(a) <= MATRIX_VIEW_MAX and len(b) <= MATRIX_VIEW_MAX
    return {
        "plain": plain_alignment(result, scheme),
        "title": title,
        "dek": dek,
        "score": result.score,
        "identity": result.identity,
        "matches": result.matches,
        "mismatches": result.mismatches,
        "gaps": result.gaps,
        "columns": len(result.aligned_a),
        "len_a": len(a),
        "len_b": len(b),
        "scheme": scheme,
        "blocks": blocks(result),
        "matrix": matrix_view(result, a, b) if show_matrix else None,
        "matrix_note": None if show_matrix else
            f"The matrix is drawn only when both sequences have at most {MATRIX_VIEW_MAX} bases.",
    }


def render_page(**kwargs):
    defaults = {
        "today": datetime.date.today().strftime("%A, %d %B %Y"),
        "presets": PRESETS,
        "s1": "", "s2": "", "preset": "",
        "scheme": Scheme(), "errors": [], "edition": None,
        "max_bases": MAX_BASES, "matrix_view_max": MATRIX_VIEW_MAX,
    }
    defaults.update(kwargs)
    return render_template("index.html", **defaults)


# ---------- routes ----------

@app.route("/", methods=["GET", "POST"])
def index():
    if request.method == "GET":
        preset_key = request.args.get("preset", "")
        if preset_key in PRESETS:
            p = PRESETS[preset_key]
            return render_page(s1=p["s1"], s2=p["s2"], preset=preset_key)
        return render_page()

    errors = []
    edition = None
    s1 = read_field("s1")
    s2 = read_field("s2")
    scheme = Scheme()
    try:
        scheme = read_scheme(request.form)
        a = clean_sequence(s1, "Sequence 1")
        b = clean_sequence(s2, "Sequence 2")
        check_lengths(a, b)
        result = align(a, b, scheme)
        edition = build_edition(a, b, scheme, result)
    except (ValueError, SequenceError) as exc:
        errors.append(str(exc))

    return render_page(s1=s1, s2=s2, scheme=scheme, errors=errors, edition=edition,
                       preset=request.form.get("preset", ""))


@app.route("/api/align", methods=["POST"])
def api_align():
    """JSON version: {"s1": "...", "s2": "...", "match": 1, "mismatch": -1, "gap": -1}."""
    data = request.get_json(silent=True) or {}
    try:
        scheme = read_scheme(data)
        a = clean_sequence(str(data.get("s1", "")), "Sequence 1")
        b = clean_sequence(str(data.get("s2", "")), "Sequence 2")
        check_lengths(a, b)
    except (ValueError, SequenceError) as exc:
        return jsonify({"error": str(exc)}), 400
    result = align(a, b, scheme)
    return jsonify({
        "score": result.score,
        "aligned_a": result.aligned_a,
        "aligned_b": result.aligned_b,
        "match_line": result.match_line,
        "matches": result.matches,
        "mismatches": result.mismatches,
        "gaps": result.gaps,
        "identity": result.identity,
    })


if __name__ == "__main__":
    app.run(debug=True)
