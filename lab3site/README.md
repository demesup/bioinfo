# Codon Diet (lab3 site)

A small Flask app. It reads virus genomes and food genomes (FASTA files), finds the genes in each, and suggests foods to limit or prefer based on which essential amino acids the virus overuses.

## Folder layout

```
lab3site/
  pythonbased/     the app (Flask + numpy)
    app.py         web routes and caching
    analysis.py    one entry point: FASTA file -> profile
    codon.py       reads FASTA, counts codons (sliding window of 3)
    protein.py     finds genes (ORFs), translates them, counts amino acids
    diet.py        compares amino acids with the average protein, builds the diet
    fetch_foods.py downloads food genomes from NCBI RefSeq
    precompute.py  analyses every virus and food once, so pages load fast
    templates/     HTML pages
    cache/         saved results (generated, not in git)
  resources/
    virus_genom/   virus genomes (FASTA, optionally .gz)
    food/          food genomes (FASTA, optionally .gz)
```

## How it works

1. **Read the genome.** A FASTA file is a `>` name line followed by DNA letters split over many lines. The app joins the letters into one array and unzips `.gz` files itself.
2. **Count codons.** A 3-letter window starts at the first letter, reads the codon, adds 1 to its counter, then moves one letter right. A genome of N letters gives N − 2 windows. Windows containing a non-ACGT letter are skipped.
3. **Find the genes.** A gene starts at ATG and ends at TAA, TAG or TGA. The app checks all 6 reading frames (3 on each strand), because viruses keep genes on both strands. Stretches shorter than 100 codons are dropped as probably random.
4. **Translate and count amino acids.** Each codon inside a gene is looked up in the genetic code table, and the 20 amino acids are counted.
5. **Compare with a normal protein.** Average protein composition (UniProt/Swiss-Prot) is the reference. The ratio is the virus share divided by the average share: ×2 means twice as much as normal.
6. **Turn it into food.** Your body makes 11 of the 20 amino acids itself, so only the 9 essential ones count: H, I, K, L, M, F, T, W, V. The top 4 overused essential amino acids are the targets. Each food's proteins are translated the same way, so each food gets its own amino acid ratios. Foods rich in the targets are listed under **Limit**, and foods low in them under **Prefer**. A food's score is the average of its ratios for the targets.

## Running it

```
cd lab3site/pythonbased
pip install -r requirements.txt
python precompute.py    # optional: fill the cache once (a few minutes)
python app.py
```

Open http://127.0.0.1:5000.

To download food genomes:

```
python fetch_foods.py              # all foods
python fetch_foods.py tomato rice  # selected foods
```

## Limits and caveats

- This is a heuristic based on the lab idea, not medical advice and not a validated treatment.
- Gene finding is simple: every ATG-to-stop stretch of at least 100 codons counts, in all frames, so some hits are random and genes can overlap.
- Food genomes come from NCBI CDS files, so their 6-frame results include some noise from frames that are not the real coding frame.
- Reference amino acid percentages are approximate Swiss-Prot averages.
- Oat and onion have no CDS file in NCBI, so they are not in the food list.
