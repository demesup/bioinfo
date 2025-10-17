import json
from pathlib import Path

from flask import Flask, abort, render_template

from analysis import analyse
from codon import CODONS, CodonProfile, find_fasta_files
from diet import AMINO_NAMES, ESSENTIAL, REFERENCE_PERCENT, build_diet, enrichment, shares
from foods import food_info
from protein import AMINO_ACIDS, MIN_CODONS

SITE_ROOT = Path(__file__).resolve().parents[1]
RESOURCES = SITE_ROOT / "resources"
VIRUS_DIR = RESOURCES / "virus_genom"
FOOD_DIR = RESOURCES / "food"
CACHE_FILE = Path(__file__).resolve().parent / "cache" / "profiles.json"
CACHE_VERSION = 2

app = Flask(__name__)


def read_cache():
    try:
        data = json.loads(CACHE_FILE.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    if data.get("version") != CACHE_VERSION:
        return {}
    return data.get("entries", {})


def write_cache(entries):
    CACHE_FILE.parent.mkdir(parents=True, exist_ok=True)
    partial = CACHE_FILE.with_suffix(".tmp")
    partial.write_text(json.dumps({"version": CACHE_VERSION, "entries": entries}), encoding="utf-8")
    partial.replace(CACHE_FILE)


_profile_cache = read_cache()


def scan(folder):
    return {
        path.relative_to(folder).as_posix(): path
        for path in find_fasta_files(folder)
    }


def load_profile(path):
    key = str(path)
    stat = path.stat()
    signature = [stat.st_size, stat.st_mtime_ns]
    entry = _profile_cache.get(key)
    if entry and entry["signature"] == signature:
        return CodonProfile.from_dict(entry["profile"], path)
    profile = analyse(path)
    _profile_cache[key] = {"signature": signature, "profile": profile.to_dict()}
    write_cache(_profile_cache)
    return profile


@app.route("/")
def index():
    viruses = []
    for key, path in scan(VIRUS_DIR).items():
        viruses.append(
            {
                "key": key,
                "name": path.name,
                "size_mb": path.stat().st_size / (1024 * 1024),
            }
        )
    foods = sorted(
        (food_info(path.name) for path in scan(FOOD_DIR).values()),
        key=lambda entry: (entry["group"], entry["label"]),
    )
    return render_template(
        "index.html",
        viruses=viruses,
        foods=foods,
        virus_dir=VIRUS_DIR,
        food_dir=FOOD_DIR,
    )


@app.route("/virus/<path:key>")
def virus(key):
    viruses = scan(VIRUS_DIR)
    if key not in viruses:
        abort(404)

    profile = load_profile(viruses[key])
    top = [
        {"codon": codon, "count": profile.counts[codon], "frequency": profile.frequency(codon) * 100}
        for codon in profile.top(10)
    ]
    all_codons = [
        {"codon": codon, "count": profile.counts[codon], "frequency": profile.frequency(codon) * 100}
        for codon in sorted(CODONS)
    ]

    observed = shares(profile.amino_counts)
    ratios = enrichment(profile.amino_counts)
    amino_rows = [
        {
            "aa": aa,
            "name": AMINO_NAMES[aa],
            "essential": aa in ESSENTIAL,
            "observed": observed[aa] * 100,
            "reference": REFERENCE_PERCENT[aa],
            "ratio": ratios[aa],
        }
        for aa in sorted(AMINO_ACIDS, key=lambda aa: (-ratios[aa], aa))
    ]

    foods = [load_profile(path) for path in scan(FOOD_DIR).values()]
    diet = build_diet(profile, foods)

    return render_template(
        "virus.html",
        key=key,
        profile=profile,
        top=top,
        all_codons=all_codons,
        amino_rows=amino_rows,
        diet=diet,
        food_dir=FOOD_DIR,
        min_codons=MIN_CODONS,
    )


if __name__ == "__main__":
    app.run(debug=True)
