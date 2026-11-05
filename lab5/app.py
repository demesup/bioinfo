"""Lab 5 web app: gel simulation (exercise 1) and repeat finder (exercise 2)."""

import random
import urllib.error

from flask import Flask, render_template, request

from fetch_ncbi import fetch_fasta
from gel import (FRAG_MAX, FRAG_MIN, N_FRAGMENTS, migration, molecular_weight,
                 random_sequence, read_fasta_text, sample_fragments)
from repeats import KMAX, KMIN, UNIT_MAX, UNIT_MIN, find_repeats, summarize

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 5 * 1024 * 1024   # uploaded file size
MAX_BASES = 200_000                                   # sequence size limit for the repeat search
MAX_ROWS = 300                                        # repeat rows shown on the page


def load_sequence(form, files, errors):
    """Sequence from an uploaded file, an NCBI accession, or a random generator. None on error."""
    source = form.get("source", "random")
    try:
        if source == "upload":
            upload = files.get("fasta")
            if upload is None or not upload.filename:
                errors.append("Choose a FASTA file.")
                return None, "upload"
            seq = read_fasta_text(upload.read().decode("utf-8", errors="replace"))
            name = upload.filename
        elif source == "ncbi":
            accession = form.get("accession", "").strip()
            if not accession:
                errors.append("Enter an NCBI accession, e.g. NC_001416.1.")
                return None, "ncbi"
            start = int(form["start"]) if form.get("start", "").strip() else None
            stop = int(form["stop"]) if form.get("stop", "").strip() else None
            text = fetch_fasta(accession, start, stop)
            seq = read_fasta_text(text)
            name = accession
        else:
            length = int(form.get("length") or 2000)
            seed = int(form.get("seed") or 1)
            if not 100 <= length <= MAX_BASES:
                errors.append(f"Random length must be between 100 and {MAX_BASES:,}.")
                return None, "random"
            seq = random_sequence(length, seed)
            name = f"random, seed {seed}"
    except (ValueError, KeyError) as exc:
        errors.append(f"Could not read the input: {exc}")
        return None, source
    except (urllib.error.URLError, OSError) as exc:
        errors.append(f"NCBI download failed: {exc}")
        return None, source
    if not seq:
        errors.append("No DNA sequence found in the input.")
        return None, source
    return (seq, name), source


def gel_view(seq, seed):
    """Ten random fragments plus the migration positions for drawing the gel."""
    rng = random.Random(seed)
    fragments = sample_fragments(seq, rng)
    lengths = [f["length"] for f in fragments]
    shortest, longest = min(lengths), max(lengths)
    lanes = []
    for i, f in enumerate(fragments, 1):
        lanes.append({
            "lane": i,
            "start": f["start"],
            "end": f["end"],
            "length": f["length"],
            "mw": f"{molecular_weight(f['length']):,.0f}",
            "top": round(migration(f["length"], shortest, longest) * 100, 1),
        })
    return lanes


@app.route("/", methods=["GET", "POST"])
def index():
    errors = []
    result = None
    form = request.form if request.method == "POST" else {}
    seed = 1
    if form:
        try:
            seed = int(form.get("seed") or 1)
        except ValueError:
            errors.append("Seed must be a whole number.")
    exercise = form.get("exercise", "both") if form else "both"
    source = form.get("source", "random") if form else "random"

    if request.method == "POST":
        loaded, source = load_sequence(form, request.files, errors)
        if loaded and not errors:
            seq, name = loaded
            result = {"name": name, "length": len(seq)}
            if exercise in ("gel", "both"):
                if len(seq) < FRAG_MIN:
                    errors.append(f"The sequence must be at least {FRAG_MIN} bases for the gel.")
                else:
                    result["lanes"] = gel_view(seq, seed)
            if exercise in ("repeats", "both"):
                if len(seq) > MAX_BASES:
                    errors.append(f"The repeat search takes up to {MAX_BASES:,} bases. "
                                  f"This sequence has {len(seq):,}.")
                else:
                    repeats = find_repeats(seq)
                    result["counts"] = summarize(repeats)
                    result["repeats"] = repeats[:MAX_ROWS]
                    result["repeat_total"] = len(repeats)

    return render_template(
        "index.html",
        errors=errors,
        result=result,
        seed=seed,
        exercise=exercise,
        source=source,
        n_fragments=N_FRAGMENTS,
        frag_min=FRAG_MIN,
        frag_max=FRAG_MAX,
        kmin=KMIN,
        kmax=KMAX,
        umin=UNIT_MIN,
        umax=UNIT_MAX,
        max_bases=MAX_BASES,
        max_rows=MAX_ROWS,
    )


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=5000, debug=True)
