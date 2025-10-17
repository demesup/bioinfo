from foods import food_info
from protein import AMINO_ACIDS

AMINO_NAMES = {
    "A": "Alanine", "C": "Cysteine", "D": "Aspartate", "E": "Glutamate", "F": "Phenylalanine",
    "G": "Glycine", "H": "Histidine", "I": "Isoleucine", "K": "Lysine", "L": "Leucine",
    "M": "Methionine", "N": "Asparagine", "P": "Proline", "Q": "Glutamine", "R": "Arginine",
    "S": "Serine", "T": "Threonine", "V": "Valine", "W": "Tryptophan", "Y": "Tyrosine",
}
REFERENCE_PERCENT = {
    "A": 8.25, "C": 1.37, "D": 5.45, "E": 6.75, "F": 3.86,
    "G": 7.07, "H": 2.27, "I": 5.96, "K": 5.84, "L": 9.66,
    "M": 2.42, "N": 4.06, "P": 4.70, "Q": 3.93, "R": 5.53,
    "S": 6.56, "T": 5.34, "V": 6.87, "W": 1.08, "Y": 2.92,
}
ESSENTIAL = "HIKLMFTWV"
TOP_OVERUSED = 4
LIST_SIZE = 5


def shares(amino_counts):
    total = sum(amino_counts.values())
    if total == 0:
        return {aa: 0.0 for aa in AMINO_ACIDS}
    return {aa: amino_counts[aa] / total for aa in AMINO_ACIDS}


def enrichment(amino_counts):
    observed = shares(amino_counts)
    return {aa: observed[aa] / (REFERENCE_PERCENT[aa] / 100) for aa in AMINO_ACIDS}


def overused_essential(profile):
    ratios = enrichment(profile.amino_counts)
    ranked = sorted(ESSENTIAL, key=lambda aa: (-ratios[aa], aa))
    return [aa for aa in ranked[:TOP_OVERUSED] if ratios[aa] > 1]


def food_entry(food, targets):
    ratios = enrichment(food.amino_counts)
    score = sum(ratios[aa] for aa in targets) / len(targets)
    reasons = [
        {
            "aa": aa,
            "name": AMINO_NAMES[aa],
            "ratio": ratios[aa],
            "direction": "above" if ratios[aa] >= 1 else "below",
        }
        for aa in targets
    ]
    richer = score >= 1
    analysis = (
        f"Across the {len(targets)} overused amino acids this food averages "
        f"{score:.2f}× the normal share, so it is "
        + ("richer than average and adds to the surplus." if richer
           else "poorer than average and supplies less of the surplus.")
    )
    return {
        **food_info(food.name),
        "score": score,
        "reasons": reasons,
        "analysis": analysis,
    }


def build_diet(virus, foods):
    targets = overused_essential(virus)
    if not targets:
        return {"targets": [], "avoid": [], "prefer": [], "total": len(foods)}

    virus_ratios = enrichment(virus.amino_counts)
    scored = [food_entry(food, targets) for food in foods]

    avoid = sorted(scored, key=lambda entry: (-entry["score"], entry["label"]))[:LIST_SIZE]
    avoid_keys = {entry["key"] for entry in avoid}
    prefer = [
        entry
        for entry in sorted(scored, key=lambda entry: (entry["score"], entry["label"]))
        if entry["key"] not in avoid_keys
    ][:LIST_SIZE]

    return {
        "targets": [
            {"aa": aa, "name": AMINO_NAMES[aa], "virus_ratio": virus_ratios[aa]}
            for aa in targets
        ],
        "avoid": avoid,
        "prefer": prefer,
        "total": len(foods),
    }


def food_dictionary(foods):
    return sorted(
        (food_info(food.name) for food in foods),
        key=lambda entry: (entry["group"], entry["label"]),
    )
