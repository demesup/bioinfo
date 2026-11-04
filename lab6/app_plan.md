# Lab 6 · App plan: detecting transposons by inverted repeats

## Goal

Build a program that:

1. generates a synthetic DNA sequence of 200–400 bases with 3–4 planted transposons,
2. finds the start and end positions of every transposon,
3. checks the result against the planted positions.

The three required layouts (separate, overlapping, nested) must work. Extra layouts are listed in the case catalogue below and are included in the tests.

## Background

- A **transposon** is a stretch of DNA flanked by two **terminal inverted repeats** (IRs).
- The right IR is the **reverse complement** of the left IR.
- A **transposase** enzyme recognizes these IRs. The app does not model the enzyme or its gene; it models only the IR pattern.
- Coordinates are **1-based and inclusive**: `start` = first base of the left IR, `end` = last base of the right IR.

## Legend for the diagrams

```
#  inverted-repeat arm (IR)      -  transposon body
.  random background DNA         |  element boundary (start / end)
```

---

## 1. Case catalogue

### 1.1 Required cases (from `task.md`)

| ID | Case | Expected detections | Must pass |
|---|---|---|---|
| C1 | Separate | 3–4 spans, no shared bases | yes |
| C2 | Overlap (partial) | 2 spans that share some bases | yes |
| C3 | Nested | 2 spans, one fully inside the other's body | yes |

### 1.2 Additional positive cases (welcome)

| ID | Case | What it tests | Expected detections |
|---|---|---|---|
| P1 | Adjacent (touching, no gap) | Right IR of A directly followed by left IR of B | 2 |
| P2 | Chain overlap | A overlaps B, B overlaps C | 3 |
| P3 | Double nesting | A contains B, B contains C | 3 |
| P4 | Nested touching outer IR | Inner element starts right after outer left IR | 2 |
| P5 | Shared IR sequence | Two elements with the same IR sequence (repeat family) | 2 |
| P6 | Minimum-size element | Length exactly `2*min_ir + min_gap` (39 bases with defaults) | 1 |
| P7 | Element at sequence start | Left IR begins at base 1 | 1 |
| P8 | Element at sequence end | Right IR ends at the last base | 1 |
| P9 | Longest allowed element | Length exactly `max_len` | 1 |
| P10 | Four elements mixed | Separate + overlap + nested in one sequence | 4 |

### 1.3 Negative cases (must NOT be detected)

| ID | Case | What it tests | Expected detections |
|---|---|---|---|
| N1 | Background only | No planted elements | 0 (false-positive check) |
| N2 | One-base mismatch in IR | IR arms not perfectly paired | 0 |
| N3 | Arms too close | Loop shorter than `min_gap` | 0 |
| N4 | Too long | Span longer than `max_len` | 0 |
| N5 | Non-inverted repeat | Same sequence repeated in the same direction (direct repeat) | 0 |
| N6 | Palindromic background | Self-complementary random region | 0 or reported as a known false positive |

---

## 2. Layout diagrams

Each diagram is schematic. Lengths are not to scale.

### C1 Separate

```
..........##########-----------##########.........##########------------##########.......
          ^ start1                      ^ end1     ^ start2                      ^ end2
```

### C2 Overlap (partial)

```
..........##########------------------###########.....
          [ A ................................]
                   ##########----------------##########.....
                   [ B .........................]
```

Simplified view:

```
..........#########----------##########----------##########.....
          |------------- A --------------|
                     |------------- B -----------------|
```

The inner IR of A is inside B's body, so both sets of IRs stay intact.

### C3 Nested

```
..........##########------------------------------------------##########......
          |-------------------------- outer A -----------------------------|
                     ##########-------------------##########
                     |----------- inner B ----------|
```

### P1 Adjacent

```
..........##########----------####################----------##########......
          |------- A --------|        |-------- B ---------|
```

### P2 Chain overlap (A–B–C)

```
..........##########-------##########------------##########
          |-------- A -------|
                   |-------- B ---------|
                                 |-------- C --------|
```

### P3 Double nesting

```
..........##########--------------------------------------------##########.....
          |--------------------------- A -----------------------------|
                     ##########-----------------------------------##########
                     |----------------------- B ------------------------|
                                ##########-----------------##########
                                |--------- C ---------|
```

### P4 Nested touching outer IR

```
..........##########-----------------------------##########.....
          |-------------------- A ----------------------|
                     ##########------------##########
                     |-------- B ---------|
```

(Inner left IR begins one base after the outer left IR ends.)

### P5 Shared IR sequence

```
..........##########----------##########.......##########-----------##########.....
          |------- A --------|                 |------- B ---------|
          both IRs use the same sequence X, reverse complement X'
```

### P6 Minimum-size element

```
..........##########--##########
          |-- (length = 2*min_ir + min_gap) --|
```

### P7 Element at start / P8 at end

```
##########-----------##########...............................
|------- A ---------|

...............................##########-----------##########
                                              |------- B ---------|
```

### P9 Longest allowed element (length = max_len)

```
..........##########--------------- ... ---------------##########.....
          |-------------------- length = max_len ----------------------|
```

### N2 One-base mismatch

```
..........##########-----------##########..........
          |-------- IR left ------|   # IR right has one mismatch
```

### N3 Arms too close

```
..........####################...........
          |-- loop < min_gap --|
```

### N5 Direct repeat (not inverted)

```
..........##########-----------##########.......
          ##########-----------##########           same direction, not reverse complement
```

---

## 3. Functionality

### 3.1 Sequence generator

- Input: `case` (any ID from section 1) and `seed`. Length is decided by the layout (200–400 for most cases),
  so no length input is needed.
- Random background (A, C, G, T).
- Plants the elements for that case.
- Element = `IR_left` + random body + `reverse_complement(IR_left)`.
  - IR length: 12–14 bases (P5 reuses one IR sequence). The IR is kept at least as long as `min_ir`, so
    planted repeats are always detectable with the default settings.
  - Body length: 20–60 bases.
- Planting rules: an IR is never overwritten by another element. Planting is checked with assertions.
- Writes the planted truth (`start`, `end`, case ID).

### 3.2 Inverted-repeat detector

| Parameter | Default | Meaning |
|---|---|---|
| `min_ir` | 12 | Minimum perfect IR length (seed k-mer) |
| `min_gap` | 15 | Minimum loop between the two arms |
| `max_len` | 400 | Largest allowed span |

Algorithm:

1. Index every k-mer (`k = min_ir`) by position.
2. For each position `i`, look up the reverse complement of its k-mer.
3. Keep matches at `j` with `j >= i + min_ir + min_gap` and `j + min_ir - i <= max_len`.
4. Extend outward while bases pair: `seq[a-1]` complements `seq[b+1]`.
5. The element is the outer left arm to the outer right arm: `(start, end)`.
6. Remove duplicate spans.
7. Discard spans shorter than `2*min_ir + min_gap`.

Flow:

```
sequence ──> k-mer index ──> reverse-complement lookup ──> filter (gap, length)
                                                             │
                 duplicates removed <── outward extension <──┘
                        │
                        v
                 list of (start, end, IR)
```

### 3.3 Evaluation

- A detected span is correct only if `start` and `end` both match a planted element exactly.
- Report: true positives, misses (false negatives), extras (false positives).
- For negative cases, any detection counts as a failure, except N6, which is logged as a known case.

### 3.4 Output

- Console: case, seed, length, table of planted vs detected spans, IR sequences, summary line.
- Optional file: FASTA sequence and JSON with planted truth and detections.

### 3.5 Entry points

- `transposons.py`: generator, detector, evaluator (pure Python, standard library only).
- `app.py`: Flask web page on top of `transposons.py`.
  - Form: case (dropdown of all IDs), seed, `min_ir`, `min_gap` (default 15), `max_len`.
  - Button **Generate & detect** shows the sequence with colored spans, the planted-vs-detected table, the IR
    sequences, and the summary.
  - Button **Download FASTA** returns the sequence and the planted truth.
- `test_transposons.py`: `unittest` runs every case in section 1 over at least 20 seeds (no web server needed).

---

## 4. Test matrix

| Group | Cases | Seeds | Pass rule |
|---|---|---|---|
| Required | C1, C2, C3 | 20 each | exact start and end for all planted elements |
| Positive extras | P1–P10 | 20 each | exact match, no extras |
| Negative | N1–N5 | 20 each | 0 detections |
| Known edge | N6 | 20 | reported, not failed |

Summary of counts:

| Type | Count | Seeds per case | Total runs |
|---|---|---|---|
| Required | 3 | 20 | 60 |
| Positive extras | 10 | 20 | 200 |
| Negative | 5 (+1 logged) | 20 | 100 (+20 logged) |
| **Total** | **18 (+1 logged)** | | **360 (+20 logged)** |

---

## 5. Acceptance criteria

- All required cases pass on every seed.
- All positive extras pass unless a limitation in section 6 explains it, and the reason is printed.
- Negative cases produce 0 detections, except where logged.
- Sequence length stays within 200–400 bases (except the P9 test, which uses `max_len` and may be longer; it will be stated in the output).
- Same seed → identical output.

---

## 6. Known limitations

- Random background can contain short accidental inverted repeats. `min_ir = 12` makes them rare, not impossible: at 10 about 1 in 20 background sequences got a false hit, at 12 one of the 40 N5 seeds did. They are counted as extras, not hidden.
- Span boundaries come from the outermost paired bases. If a flank accidentally pairs with the other flank, the span can be a few bases too long.
- P5 (shared IR sequence) can make the detector report both elements from a single shared seed. Expected to need a tie-breaking rule.
- The transposase gene is not modeled.
- The sequence is synthetic, not a real genome.

---

## 7. Files

- `lab6/transposons.py` — generator, detector, evaluator
- `lab6/app.py` — Flask web page
- `lab6/templates/index.html` — the page
- `lab6/test_transposons.py` — tests for the test matrix
- `lab6/requirements.txt` — `flask>=3.1`
- `lab6/README.md` — how to run, short explanation
- `lab6/app_plan.md` — this file

## 8. Decisions

- Python with one light dependency: Flask, the same as lab 4. The detector itself uses only the standard library.
- Web page for the app, with a `unittest` file for the test matrix.
- Defaults: `min_ir = 12`, `min_gap = 15`, `max_len = 400`.
- Extra cases P1–P10 and N1–N6 are included, not only C1–C3.
