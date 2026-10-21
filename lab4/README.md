# Lab 4 · Rebuilding a genome from random samples

Take the entire genome of a virus (NC_030692.1, Borna disease virus 2, copied from lab 2), cut it into
2000 random samples of 100–120 bases, keep the samples in a list, and try to rebuild the genome from them.

## Run it

```
cd lab4
pip install -r requirements.txt
python app.py
```

Open http://127.0.0.1:5000. Change the sample count, length range, minimum overlap or seed in the form and press
**Sample & rebuild**. The same seed always gives the same samples.

## Files

- `reassembly.py` the algorithm: read the FASTA file, draw the samples, remove samples contained in others,
  find overlaps, glue them greedily (longest overlap first), and check the result against the genome.
- `app.py` Flask interface.
- `templates/index.html` the page (coverage chart, rebuilt contigs, stored samples, diagnosis).
- `resources/virus_genom/` the genome FASTA.

## How the rebuild works

1. A sample is an entry in a list: its index, its sequence, and (for checking only) its start in the genome.
   The rebuild never uses the start.
2. Samples fully inside a longer sample add nothing and are dropped.
3. For every pair of samples, find the longest suffix of one that is a prefix of the other (at least the minimum overlap).
4. Sort the overlaps from longest to shortest and join samples greedily, skipping any join that would reuse a
   sample or close a loop.
5. Each chain of joined samples is a contig. The contigs are compared with the genome.

## Main problem with this approach

- **The ends are under-sampled.** The first and last bases are covered only by samples that start or end exactly
  there. With 2000 samples of this genome, the start is covered only ~20% of the time, so the rebuild usually misses
  the first and last ~10 bases.
- **Repeats make overlaps ambiguous.** A sequence that occurs twice gives two candidate next samples with the same
  overlap, and the greedy join can pick the wrong one. The NC_030692.1 genome has no repeat of 30 bases or more,
  so this does not happen here; a synthetic genome with a repeated 200 bp block produced wrong joins and split contigs.
- With too few samples (100–400 here) there are gaps and many contigs. About 800 samples (depth ~10×) were enough
  to cover every interior base.
