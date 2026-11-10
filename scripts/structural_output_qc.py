#!/usr/bin/env python3
"""Describe archived search-output lengths/identifiers, without inferring cause."""
import argparse
import ast
import collections
import csv
import hashlib
import json
import statistics
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--input", type=Path, required=True)
parser.add_argument("--output", type=Path, required=True)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
summaries = []
id_sets = {}
for source in ("iso", "mag"):
    for subset in ("any_unmapped", "stru_only_mapped"):
        path = args.input / ("tn_" + source + "_" + subset + "_top1.fasta")
        lengths, ids, partial = [], [], collections.Counter()
        digest = hashlib.sha256()
        current, length = None, 0
        with path.open("rb") as handle:
            for raw in handle:
                digest.update(raw)
                line = raw.decode().strip()
                if line.startswith(">"):
                    if current is not None:
                        ids.append(current); lengths.append(length)
                    current = line[1:].split()[0]
                    length = 0
                    for word in line.replace(";", " ").split():
                        if word.startswith("partial="):
                            partial[word] += 1
                else:
                    length += len(line)
        if current is not None:
            ids.append(current); lengths.append(length)
        id_sets[source + "_" + subset] = set(ids)
        summaries.append({
            "source": source, "subset": subset, "path": str(path),
            "sha256": digest.hexdigest(), "records": len(ids),
            "unique_ids": len(set(ids)), "duplicate_ids": len(ids)-len(set(ids)),
            "min_length": min(lengths), "median_length": statistics.median(lengths),
            "mean_length": statistics.mean(lengths), "max_length": max(lengths),
            "below_100_aa": sum(n < 100 for n in lengths),
            "partial_flags_in_headers": dict(partial),
        })
        histogram = collections.Counter(lengths)
        with (args.output / (source + "_" + subset + "_lengths.tsv")).open("w") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["amino_acids", "representatives"])
            writer.writerows(sorted(histogram.items()))
overlap = {source: len(id_sets[source+"_any_unmapped"] & id_sets[source+"_stru_only_mapped"])
           for source in ("iso", "mag")}
mapping_checks = {}
for source, filename in [("iso", "target_mapping_stats_top1_full.tsv"), ("mag", "magtarget_mapping_stats_top1_full.tsv")]:
    path = args.input / filename
    with path.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    queries = []
    for row in rows:
        members = ast.literal_eval(row["clusters"])
        if not isinstance(members, list) or not all(isinstance(x, str) for x in members):
            raise ValueError("Unexpected clusters field in " + str(path))
        queries.extend(members)
    mapped = set(queries)
    mapping_checks[source] = {
        "path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "target_rows": len(rows), "unique_targets": len({r["target"] for r in rows}),
        "sum_unique_query_count": sum(int(r["unique_query_count"]) for r in rows),
        "listed_query_occurrences": len(queries), "distinct_listed_queries": len(mapped),
        "unmapped_ids_in_mapping_table": len(id_sets[source+"_any_unmapped"] & mapped),
        "structure_only_ids_absent_from_mapping_table": len(id_sets[source+"_stru_only_mapped"] - mapped),
    }
report = {"summaries": summaries, "overlap_unmapped_structure_only": overlap,
          "mapping_checks": mapping_checks,
          "limitations": "These are selected output subsets, not all query representatives. Length distributions cannot identify why queries failed or establish fragmentation. Missing partial flags do not establish complete genes. Raw amino-acid/3Di pairing, execution coverage and threshold sensitivity remain untested."}
(args.output / "summary.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
