# Lab 8 · Needleman–Wunsch global alignment

A Flask web app that aligns two DNA sequences with the Needleman–Wunsch algorithm and prints the result as a newspaper edition.

## Files

- `nw_align.py`: the algorithm only (matrix fill, traceback, scoring). No input or output code.
- `test_nw_align.py`: unit tests for the algorithm, including the task table (T1–T6) and a check against a brute-force reference.
- `app.py`: Flask routes, input handling, and the page data. Also a JSON endpoint.
- `templates/index.html`, `static/style.css`: the page.
- `requirements.txt`: `flask>=3.1`.
- `task.md`: the assignment.

## Run

```
pip install -r requirements.txt
python app.py
```

Then open http://127.0.0.1:5000 in a browser.

Run the tests without the web server:

```
python -m unittest -v test_nw_align
```

## Using the page

- Pick a preset, or paste a sequence into each box. FASTA text is accepted: header lines starting with `>` are ignored.
- Uploading a file replaces the text in that box.
- Set the match, mismatch and gap scores. Defaults are +1, −1, −1. Each must be a whole number between −10 and +10.
- The page shows the score, identity, the alignment with a match line, and the DP matrix as an interactive heatmap:
  - colour runs from blue (low) to red (high), with a legend;
  - the traceback path is drawn as a dark line through the cells;
  - hovering shows the cell's indices, the letters it ends on, and its value;
  - zoom with the mouse wheel, the + / − buttons, or a double-click; pan by dragging; "Fit" resets the view;
  - the numbers appear inside the cells once they are large enough to hold them.
  The matrix is drawn only when both sequences have at most 500 bases.
- Each sequence is limited to 1000 bases.

## JSON endpoint

```
POST /api/align
Content-Type: application/json

{"s1": "ACCGTGAAGCCAATAC", "s2": "AGCGTGCAGCCAATAC", "match": 1, "mismatch": -1, "gap": -1}
```

The response contains `score`, `aligned_a`, `aligned_b`, `match_line`, `matches`, `mismatches`, `gaps` and `identity`. Invalid input returns status 400 with an `error` message.

## Method and choices

- **Recurrence:** `F[i][j] = max(diagonal + s(a_i, b_j), up + gap, left + gap)`. The first row and column are multiples of the gap score.
- **Traceback tie-break:** diagonal first, then up, then left. This makes the output deterministic when several optimal alignments exist.
- **Identity:** identical columns divided by all alignment columns, to one decimal place.
- **Input cleaning:** whitespace is removed and letters are upper-cased. Any character other than A, C, G or T is rejected with a message that names it.
- **Reference result:** for `ACCGTGAAGCCAATAC` / `AGCGTGCAGCCAATAC` with the default scheme, the score is 12 (14 matches, 2 mismatches, identity 87.5%).

## Limits

- Global alignment only. Local alignment is not implemented.
- Time and memory grow with the product of the two lengths, which is why the input is capped at 1000 bases per sequence.
- Only one optimal alignment is returned. Others may exist with the same score.
