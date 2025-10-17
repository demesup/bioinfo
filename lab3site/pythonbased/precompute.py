import time

from app import FOOD_DIR, VIRUS_DIR, load_profile, scan


def main():
    for label, folder in (("virus", VIRUS_DIR), ("food", FOOD_DIR)):
        for path in scan(folder).values():
            started = time.time()
            profile = load_profile(path)
            print(f"{label}: {path.name} ({profile.valid_windows:,} windows, {time.time() - started:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
