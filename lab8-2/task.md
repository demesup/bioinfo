Implement a software application that DNA patterns from DNA sequence if gene promotors.
Compute the (C+G)% and the information context values from each sliding window(Sw) to ensure that the alg. imp. works correctly, use the folllowing steps:

1. Use S="CGGACTGATCTATCT[A(27)]CJTAGCATCTATCGATCTATCTAGCGATCTA"
2. use a sliding window of length 30
3. build a funciton to process (C+G) content
the value that function must return is CG almost equal 29.27
4. build a function to process the information content
the value that function must return is IC almost equal 53
5. plot the pattern on the chart
6. calculate the center of weight of the pattern
7. take the center of each pattern and plot it on a second chart
8. take a dna sequence of a promotor and generate a pattern. Open Promk(i suppose this: [link](https://github.com/Gagniuc/PromKappa-2.0-makes-Objective-Digital-Stains)) from GitHub, run it to check if your pattern if the same
## Formulas (from the board photo)

Sequence and sets:

S = {x_1, ..., x_|S|}, where x_i is one base (A, C, G or T).

Information content of a window S (the value the task calls IC):

σ(S) = 100 − ( Σ_{u=1}^{|S|−1} ( Σ_{i=1}^{|S|−u} f(x_i, x_{u+i}) ) / (|S|−u) ) × 100 / (|S|−1)

Equivalently: σ(S) = 100 − 100 · (mean over lags u of the fraction of equal pairs at lag u).

Pair function:

f(x_i, x_{u+i}) = +1 if x_i = x_{u+i}
f(x_i, x_{u+i}) = 0  if x_i ≠ x_{u+i}

Reading note: the photo writes "(|S|−u) × 100" inside the fraction. Taken literally, that divides by 100 twice and gives σ ≈ 99.99 for every window, which cannot be the intended value. The implementation multiplies by 100 once, so σ is a percentage in 0–100.

## Notes on the task

- In S the photo shows "CG" where the text has "CJ". J is not a DNA base, so the app uses G. The app rejects J if it is typed in.
- [A(27)] means 27 copies of A. The app expands this notation.
- The (C+G)% of a window is (count of C + count of G) / window length × 100.
- The center of weight of a pattern uses weight 1 for each G or C base and 0 for A or T. Positions are 1-based. The centre is Σ(p_j · w_j) / Σ(w_j).