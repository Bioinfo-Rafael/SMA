"""Check for repeated public accessions across the v2 studies using GEO family SOFT."""

import argparse
import csv
import gzip
import re
import subprocess
import time
from pathlib import Path

import pandas as pd


def family(gse, cache):
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:6]}nnn/{gse}/soft/{gse}_family.soft.gz"
    path = cache / f"{gse}.soft.gz"
    if not path.exists():
        time.sleep(0.5)
        payload = subprocess.check_output(["curl", "-fsSL", "--retry", "2", url])
        gzip.decompress(payload)  # Only cache complete gzip files.
        path.write_bytes(payload)
    with gzip.open(path, "rt") as stream:
        return stream.read()


def accession(text, pattern):
    hits = re.findall(pattern, text, flags=re.MULTILINE)
    if len(hits) != 1:
        raise ValueError(f"Expected one {pattern}, got {hits}")
    return hits[0]


def records(gse, text):
    pmid = accession(text, r"^!Series_pubmed_id = (\d+)")
    samples = text.split("^SAMPLE = ")[1:]
    if not samples:
        raise ValueError(f"No samples in {gse}")
    for sample in samples:
        yield {
            "gse": gse,
            "pmid": pmid,
            "gsm": accession(sample, r"^!Sample_geo_accession = (GSM\d+)"),
            "biosample": accession(sample, r"^!Sample_relation = BioSample: .*?(SAMN\d+)"),
            "sra_experiment": accession(sample, r"^!Sample_relation = SRA: .*?(SRX\d+)"),
            "species": accession(sample, r"^!Sample_organism_ch1 = (.+)"),
        }


def main(out, cache):
    cache.mkdir(parents=True, exist_ok=True)
    with (out / "qc.csv").open() as stream:
        series = [row["gse"] for row in csv.DictReader(stream)]
    rows = [row for gse in series for row in records(gse, family(gse, cache))]
    table = pd.DataFrame(rows)
    for name in ["gsm", "biosample", "sra_experiment"]:
        counts = table.groupby(name).gse.nunique()
        print(name, "unique", len(counts), "shared across series", (counts > 1).sum())
    table.to_csv(out / "accessions.csv", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Directory containing qc.csv")
    parser.add_argument("--cache", type=Path, required=True)
    args = parser.parse_args()
    main(args.out, args.cache)
