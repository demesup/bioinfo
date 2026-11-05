"""Download a DNA sequence from NCBI as FASTA (lab 5).

Uses the NCBI E-utilities efetch service. No API key is needed for a few requests.

Examples:
    python fetch_ncbi.py NC_001416.1 --start 1 --stop 2000 -o lambda_1_2000.fasta
    python fetch_ncbi.py NC_001416.1 -o lambda_full.fasta      # whole record

Find accessions at https://www.ncbi.nlm.nih.gov/nuccore (any nucleotide record ID works).
The same request with curl:
    curl "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001416.1&seq_start=1&seq_stop=2000&rettype=fasta&retmode=text" -o out.fasta
"""

import argparse
import urllib.error
import urllib.parse
import urllib.request

EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def fetch_fasta(accession, start=None, stop=None, timeout=30):
    params = {"db": "nuccore", "id": accession, "rettype": "fasta", "retmode": "text"}
    if start is not None:
        params["seq_start"] = start
    if stop is not None:
        params["seq_stop"] = stop
    url = f"{EFETCH}?{urllib.parse.urlencode(params)}"
    with urllib.request.urlopen(url, timeout=timeout) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    if not text.startswith(">"):
        raise ValueError(f"NCBI did not return FASTA for {accession}: {text[:200]!r}")
    return text


def main():
    parser = argparse.ArgumentParser(description="Download a nucleotide sequence from NCBI as FASTA.")
    parser.add_argument("accession", help="e.g. NC_001416.1")
    parser.add_argument("--start", type=int, help="first base (1-based)")
    parser.add_argument("--stop", type=int, help="last base (1-based, inclusive)")
    parser.add_argument("-o", "--output", default=None, help="file to write (default: print to screen)")
    args = parser.parse_args()

    try:
        text = fetch_fasta(args.accession, args.start, args.stop)
    except (urllib.error.URLError, ValueError) as exc:
        raise SystemExit(f"Download failed: {exc}")

    if args.output:
        with open(args.output, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        bases = sum(len(line.strip()) for line in text.splitlines() if not line.startswith(">"))
        print(f"Saved {bases} bases to {args.output}")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
