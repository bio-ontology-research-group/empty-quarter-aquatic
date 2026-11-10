#!/usr/bin/env python3
"""Create a coverage-aware statistical input without changing archived tables."""
import argparse
import csv
from pathlib import Path
from review_reproducibility import ROOT, read

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
rows = read(ROOT / "analyses-ibex/12_phylo_trait/trait_table.tsv")
cw = {r["catalog_key"]: r for r in read(ROOT / "analyses-ibex/crosswalk.tsv")}
metadata = {r["GenomeID"]: r for r in read(ROOT / "provenance/evidence/genome-metadata.tsv")}
changes = []
for r in rows:
    c = cw[r["catalog_key"]]
    expected = next(x[3:] for x in metadata[c["genome"]]["GTDB classification"].split(";") if x.startswith("c__"))
    if r["class"] != expected:
        changes.append([r["catalog_key"], "class", r["class"], expected])
        r["class"] = expected
    if c["has_model"] != "yes":
        for col in ["cysteate", "sox_thiosulf", "nif_nitrogenase", "rubisco_cbb", "hyd_nife"]:
            changes.append([r["catalog_key"], col, r[col], "NA"])
            r[col] = "NA"
with (args.output / "trait_table.tsv").open("w") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)
with (args.output / "input-corrections.tsv").open("w") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["catalog_key", "field", "archived", "corrected"])
    writer.writerows(changes)
print(f"Applied {len(changes)} explicit input corrections; original inputs preserved.")
