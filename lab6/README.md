# Lab 6 · Detecting transposons by inverted repeats

A transposon is a stretch of DNA flanked by two inverted repeats (the right arm is the reverse complement of the
left arm). This lab generates synthetic sequences with planted transposons and finds them again by searching for
those inverted repeats. A web page shows the sequence, the planted and detected positions, and a pass/fail check.

## Run it

```
cd lab6
pip install -r requirements.txt
python app.py
```

Open http://127.0.0.1:5000. Pick a case, a seed, and the detector settings, then press **Generate & detect**.
The same case and seed always give the same sequence. **Download FASTA** saves the sequence with the planted
coordinates in the header.

Command line, without the page:

```
python transposons.py --case C2 --seed 7
python -m unittest test_transposons
```

## Analyze a FASTA file

Open http://127.0.0.1:5000/analyze, choose a FASTA file (plain or `.gz`), and press **Analyze file**. The app
finds candidate transposons in every record: inverted repeats of at least `min_ir` bases (default 10), with no
upper limit on the element length (leave `max_len` blank).

- Up to 2,000,000 bases per upload. Larger files are rejected with a message.
- Short repeats in a long sequence occur by chance. At `min_ir` 10, a 1 Mb random sequence has hundreds of
  thousands of chance hits, so treat them as candidates and raise `min_ir` (12–16) for the strongest ones.
- The table shows the first 500 candidates; the strip above it shows where they fall along the record.
- Letters other than A, C, G, T (such as N) are skipped: no repeat is counted across them.

## Files

- `transposons.py` generator, detector, evaluator (standard library only).
- `app.py` Flask page and FASTA download.
- `templates/index.html` the page.
- `test_transposons.py` tests: every case over 20 seeds.
- `app_plan.md` the plan, with the case catalogue and test matrix.
- `task.md` the assignment.

## Detector settings

| Setting | Default | Meaning |
|---|---|---|
| `min_ir` | 12 | shortest inverted repeat (arm) |
| `min_gap` | 15 | shortest loop between the two arms |
| `max_len` | 400 | longest allowed transposon (start to end) |

Coordinates are 1-based and inclusive.

## Cases

The page runs all 10 cases at once. Required: C1 separate, C2 overlapping, C3 nested. Positive: P1 adjacent,
P2 double nesting, P3 element at the sequence end. Negative (must detect nothing): N1 background only, N2 one-base
mismatch, N3 arms too close, N4 too long. The larger case list in `app_plan.md` is the full catalogue; only these
10 are implemented.

## Known limitations

- P5 (two transposons sharing the same arm sequence) also reports cross-pairs between their arms, so there are
  extra spans. All planted spans are still found.
- A random background can contain an accidental inverted repeat. It is reported as an extra, not hidden.
- The transposase gene is not modeled; only the inverted repeats are.
