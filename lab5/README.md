# Lab 5 · Gel electrophoresis and repeat detection

Assignment: [task.md](task.md). The scripts use only the standard library (Python 3). The web app needs Flask.

## Web app

```
pip install flask
python app.py
```

Open http://127.0.0.1:5000. Choose a source and press **Run**:

- **FASTA file**: upload a `.fasta`, `.fa`, or `.txt` file (first record is used, up to 5 MB).
- **NCBI accession**: for example `NC_001416.1`, with optional start and stop. The app downloads it with `fetch_ncbi.py`, so it needs internet access.
- **Random**: a random sequence of the given length and seed.

Exercise 1 draws a gel with 10 lanes. Each band sits where its fragment stopped. Exercise 2 shows counts per length
and a table of repeated segments. The repeat search takes up to 200,000 bases. The table shows the first 300 rows.

## Command line

## Get a sequence from NCBI · `fetch_ncbi.py`

```
python fetch_ncbi.py NC_001416.1 --start 1 --stop 2000 -o sample_lambda_1_2000.fasta
```

Or with curl (Windows 10/11 has `curl.exe`):

```
curl "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001416.1&seq_start=1&seq_stop=2000&rettype=fasta&retmode=text" -o sample_lambda_1_2000.fasta
```

`NC_001416.1` is phage lambda. `--start` and `--stop` cut out a 1000–3000 base window. Any NCBI nucleotide
accession works. `sample_lambda_1_2000.fasta` was downloaded this way and tested.

## Exercise 1: gel simulation · `gel.py`

```
python gel.py path/to/ncbi_sequence.fasta
python gel.py --random --seed 3          # no file needed
```

- Reads the first FASTA record (download a 1000–3000 base sequence from NCBI), or makes a random one.
- Takes 10 random fragments, each 100–3000 bases, and stores them in a list.
- Molecular weight = bases × 650 Da (double-stranded DNA).
- Migration: linear in log10(size). The shortest fragment runs to the front (1.00), the longest stays near the wells (0.00).
- Prints a table and an ASCII gel with one lane per fragment.

## Exercise 2: repeats of 6–10 bases · `repeats.py`

```
python repeats.py path/to/ncbi_sequence.fasta
python repeats.py --random --seed 3 --show 20
```

- Finds tandem repeats of 6 to 10 bases: a unit of 3 to 5 bases repeated back-to-back (ATGATG = ATG × 2,
  ATGATGATG = ATG × 3, ACGTACGT = ACGT × 2, ACGTAACGTA = ACGTA × 2). Each occurrence is listed, and occurrences may overlap.
- Prints a count per length and the positions (1-based start) of each repeated segment, with its unit and copies.
- Segments with N or other non-ACGT letters are skipped.

## Known limits

- A longer run is listed through its shorter windows. For example, ATGATGATG (9 bases, 3 copies) also appears as
  ATGATG at positions 1 and 4, because both windows are tandem repeats of 6 bases.
