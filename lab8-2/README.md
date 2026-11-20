# Lab 8-2 · Sliding-window (C+G)% and information content

A tkinter desktop app that slides a window along a DNA sequence and computes, for each window, the (C+G)% and the information content σ. It draws the pattern of the sequence and the centre of weight of every window.

## Files

- `pattern.py`: the algorithms only (cleaning, (C+G)%, information content, sliding windows, centre of weight).
- `gui.py`: the tkinter window and the three charts.
- `compare_promkappa.py`: step 8 check against PromKappa's saved results.
- `test_pattern.py`: unit tests, including hand-computed values and a port of PromKappa's IC.
- `task.md`: the assignment, with the formulas from the board photo.

## Run

Standard library only (tkinter ships with Python). No install needed.

```
python gui.py
```

Run the tests without the window:

```
python -m unittest -v test_pattern
```

## Using the app

- The sequence box starts with the task sequence `S`. Paste any sequence, or use "Open FASTA…". FASTA header lines are ignored. `[A(27)]` means 27 copies of A.
- Set the window length (default 30) and press Analyse.
- Tabs:
  - **Windows**: one row per window with start, end, window sequence, (C+G)%, IC and centre of weight. Selecting a row highlights that window in both charts.
  - **Chart 1: pattern**: the sequence as bars (1 for G or C, flat for A or T). The shaded area is the selected window, and the red line is the centre of weight of S.
  - **Chart 2: centres**: the centre of weight of each window, plotted against the window's start. The red line is the centre of S.

## Method

- **(C+G)%** of a window: (count of C + count of G) / window length × 100.
- **Information content** of a window S (|S| = window length, x_i = i-th base):

  σ(S) = 100 − 100 · (1 / (|S| − 1)) · Σ_{u=1}^{|S|−1} ( Σ_{i=1}^{|S|−u} f(x_i, x_{u+i}) ) / (|S| − u)

  with f(a, b) = 1 if a = b, else 0. So σ is 100 minus 100 times the average, over all lags u, of the fraction of equal pairs at lag u. Values lie in 0–100.
  The photo writes "× 100" inside the fraction. Taken literally, the value is always about 99.99, so the app uses the reading above. See `task.md`.
- **Centre of weight** of a pattern: weight 1 for each G or C base and 0 for A or T. Positions are 1-based, and the centre is Σ(p_j · w_j) / Σ(w_j). For a window, the centre is converted to S coordinates.

## Check against the task values

The task says the functions must return CG ≈ 29.27 and IC ≈ 53 for the task sequence with window 30. The app shows what it actually computes, and the tests check the formulas directly:

| Quantity | Task | Computed |
|---|---|---|
| (C+G)% of S (whole sequence, 73 bases) | — | 27.40 |
| (C+G)% of a 30-base window | 29.27 | No window gives 29.27. Window values are multiples of 100/30 (3.33), so the closest is 30.00 (bases 34–63). |
| IC of S (whole sequence) | — | 69.97 |
| IC of a 30-base window | 53 | Window 4–33 gives 53.17, the closest. Other windows range from about 26 to 78. |

The sequence in the task has "CJTAG" in the text and "CGTAG" in the photo. The app uses G. The task targets therefore cannot be matched exactly by any 30-base window. The likely source of the 29.27 target is not known.

## Step 8: promoter pattern and PromKappa

**Generating a pattern.** Choose "Open FASTA…" and pick a promoter from the Record list (the file is `gene_promoters_complete.fa` from the PromKappa repository). The app then draws Chart 3: one point per window, with x = (C+G)% and y = Kappa IC. Kappa IC is PromKappa's name for the average percent of equal pairs, which equals 100 − σ. The centre is the mean of the points, as in PromKappa.

**Comparing with PromKappa.** `compare_promkappa.py` recomputes the mean C+G and mean Kappa IC for every promoter in PromKappa's `results.htm`, with window 30 and step 1 (PromKappa's defaults).

```
python compare_promkappa.py <gene_promoters_complete.fa> <results.htm>
```

The PromKappa program itself was **not run**: the sandbox blocked running the downloaded `PromKappa.exe`. The check therefore uses two things instead:

1. **Formula check (passed).** `test_pattern.py` contains a literal port of PromKappa's VB6 `IC()` function from `Kappa.bas`. Our Kappa IC agrees with it, to 2 decimals, on every window of the task sequence.
2. **Saved results check (did not match).** On the repository's data, the script compared 305 promoters. None agreed within 0.01 on both values. For `ABI1` the saved file gives average C+G 33.1 and average KIC 27.38. Our values from the FASTA file are 56.89 and 29.37. The plain G+C content of that promoter is 56.3%, which agrees with our mean. Reverse complement and complement give the same numbers. The saved file therefore does not match the FASTA in the repository under the stated definition, and I did not find the cause. Running PromKappa on that FASTA would settle whether the saved file is stale or the port is wrong.

## Not done yet

- Running PromKappa itself. This needs your permission to run `PromKappa.exe` from the cloned repository (or you can run it yourself and send the output).
