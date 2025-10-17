import re
import shutil
import sys
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

NCBI = "https://ftp.ncbi.nlm.nih.gov/genomes"
FOOD_DIR = Path(__file__).resolve().parents[1] / "resources" / "food"
DATABASES = ("refseq", "genbank")
CATEGORIES = ("vertebrate_mammalian", "vertebrate_other", "invertebrate", "plant", "fungi")

FOODS = {
    "beef": "Bos_taurus",
    "lamb": "Ovis_aries",
    "goat": "Capra_hircus",
    "turkey": "Meleagris_gallopavo",
    "duck": "Anas_platyrhynchos",
    "chicken": "Gallus_gallus",
    "pork": "Sus_scrofa",
    "salmon": "Salmo_salar",
    "trout": "Oncorhynchus_mykiss",
    "tilapia": "Oreochromis_niloticus",
    "cod": "Gadus_morhua",
    "shrimp": "Penaeus_monodon",
    "rice": "Oryza_sativa",
    "corn": "Zea_mays",
    "wheat": "Triticum_aestivum",
    "soy": "Glycine_max",
    "barley": "Hordeum_vulgare",
    "oat": "Avena_sativa",
    "potato": "Solanum_tuberosum",
    "tomato": "Solanum_lycopersicum",
    "carrot": "Daucus_carota",
    "cabbage": "Brassica_oleracea",
    "onion": "Allium_cepa",
    "apple": "Malus_domestica",
    "grape": "Vitis_vinifera",
    "banana": "Musa_acuminata",
    "orange": "Citrus_sinensis",
    "strawberry": "Fragaria_vesca",
}

ASSEMBLY_PATTERN = re.compile(r'href="(GC[AF]_[^"]+/)"')
CDS_PATTERN = re.compile(r'href="([^"]*_cds_from_genomic\.fna\.gz)"')


def read(url):
    with urllib.request.urlopen(url, timeout=60) as response:
        return response.read().decode("utf-8", errors="replace")


def assembly_folders(species):
    for database in DATABASES:
        for category in CATEGORIES:
            base = f"{NCBI}/{database}/{category}/{species}/latest_assembly_versions/"
            try:
                page = read(base)
            except urllib.error.HTTPError:
                continue
            folders = [base + match for match in ASSEMBLY_PATTERN.findall(page)]
            if folders:
                return folders
    return []


def cds_url(folders):
    for folder in folders:
        match = CDS_PATTERN.search(read(folder))
        if match:
            return folder + match.group(1), folder
    return None, folders[0] if folders else None


def download(url, target):
    partial = target.with_suffix(target.suffix + ".part")
    with urllib.request.urlopen(url, timeout=60) as response, open(partial, "wb") as handle:
        shutil.copyfileobj(response, handle, length=1024 * 1024)
    partial.replace(target)


def fetch_food(name, species):
    target = FOOD_DIR / f"{name}.fna.gz"
    if target.exists():
        return f"{name}: already present"
    folders = assembly_folders(species)
    if not folders:
        return f"{name}: FAILED no NCBI assembly folder for {species}"
    url, _ = cds_url(folders)
    if url is None:
        return f"{name}: FAILED no CDS file in any of {len(folders)} assemblies"
    download(url, target)
    return f"{name}: saved {target.stat().st_size / (1024 * 1024):.1f} MB"


def main(names):
    FOOD_DIR.mkdir(parents=True, exist_ok=True)
    selected = {name: FOODS[name] for name in names} if names else FOODS
    with ThreadPoolExecutor(max_workers=8) as pool:
        futures = [pool.submit(fetch_food, name, species) for name, species in selected.items()]
        for future in futures:
            print(future.result(), flush=True)


if __name__ == "__main__":
    unknown = [name for name in sys.argv[1:] if name not in FOODS]
    if unknown:
        sys.exit(f"unknown food(s): {', '.join(unknown)}; choose from {', '.join(FOODS)}")
    main(sys.argv[1:])
