#!/usr/bin/env python3
"""Audit archived analysis tables without modifying original results.

This reproduces joins, coverage and multiplicity arithmetic, not the upstream
assembly, annotation, trait fitting or metabolic-model reconstruction.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def read(path):
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def bh(values, family_size):
    ordered = sorted(values.items(), key=lambda pair: pair[1])
    running = 1.0
    adjusted = {}
    for rank in range(len(ordered), 0, -1):
        name, value = ordered[rank - 1]
        running = min(running, value * family_size / rank)
        adjusted[name] = running
    return adjusted


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    paths = {
        "crosswalk": ROOT / "analyses-ibex/crosswalk.tsv",
        "traits": ROOT / "analyses-ibex/12_phylo_trait/trait_table.tsv",
        "statistics": ROOT / "analyses-ibex/12_phylo_trait/stats_results.tsv",
        "metadata": ROOT / "provenance/evidence/genome-metadata.tsv",
    }
    data = {key: read(path) for key, path in paths.items()}
    cw = {r["catalog_key"]: r for r in data["crosswalk"]}
    traits = {r["catalog_key"]: r for r in data["traits"]}
    metadata = {r["GenomeID"]: r for r in data["metadata"]}
    if len(cw) != len(data["crosswalk"]) or len(traits) != len(data["traits"]):
        raise ValueError("Duplicate catalogue keys")
    if set(cw) != set(traits):
        raise ValueError("Crosswalk and trait key sets differ")
    missing_models = [r for r in data["crosswalk"] if r["has_model"] != "yes"]
    model_traits = ["cysteate", "sox_thiosulf", "nif_nitrogenase", "rubisco_cbb", "hyd_nife"]
    unsupported = [{"catalog_key": r["catalog_key"], "genome": r["genome"],
                    "encoded_traits": {t: traits[r["catalog_key"]][t] for t in model_traits}}
                   for r in missing_models]
    class_mismatches = []
    for key, r in cw.items():
        taxon_class = next(x[3:] for x in metadata[r["genome"]]["GTDB classification"].split(";") if x.startswith("c__"))
        if r["class"] != taxon_class:
            class_mismatches.append({"catalog_key": key, "crosswalk_class": r["class"], "metadata_class": taxon_class})
    finite = {r["trait"]: float(r["phyloglm_p"]) for r in data["statistics"] if r["phyloglm_p"] != "NA"}
    adjusted_finite = bh(finite, len(finite))
    adjusted_planned = bh(finite, len(data["statistics"]))
    report = {
        "catalogue_genomes": len(cw),
        "model_coverage": {site: {"catalogue": sum(r["site"] == site for r in cw.values()),
                                  "with_model": sum(r["site"] == site and r["has_model"] == "yes" for r in cw.values())}
                           for site in sorted({r["site"] for r in cw.values()})},
        "model_missing_but_binary_traits_encoded": unsupported,
        "class_mismatches": class_mismatches,
        "multiplicity": {"planned": len(data["statistics"]), "finite": len(finite),
                         "BH_finite": adjusted_finite, "BH_planned_sensitivity": adjusted_planned},
        "inputs": {name: {"path": str(path.relative_to(ROOT)), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}
                   for name, path in paths.items()},
        "limitations": "Checks archived snapshots and rounded p-values only. Missing model-derived measurements require upstream reconciliation; no biological absence is inferred from a missing model. No model fitting or upstream processing is reproduced.",
    }
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "audit.json").write_text(json.dumps(report, indent=2) + "\n")
    with (args.output / "adjusted-trait-tests.tsv").open("w") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["trait", "nominal_p", "BH_10_finite", "BH_12_planned_sensitivity"])
        for r in data["statistics"]:
            name = r["trait"]
            writer.writerow([name, r["phyloglm_p"], adjusted_finite.get(name, "NA"), adjusted_planned.get(name, "NA")])
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
