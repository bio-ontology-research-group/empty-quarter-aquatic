#!/usr/bin/env python3
"""Part D check: the genus inventories, Table 2 counts and Venn sectors follow from the shipped ASV, Bracken and
isolate tables, and the manuscript states the regenerated values. Exit 0 when all hold.
(PERMANOVA values are read from results/permanova.tsv; rerun scripts/50_permanova.R with R and vegan to rebuild it.)"""
import csv, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; RES = HERE / "results"
bad = []
files = ["es_genus_counts.tsv", "genus_presence.tsv", "table2_counts.tsv", "venn_counts.tsv", "per_sample_metrics.tsv"]
before = {f: (RES / f).read_text() for f in files}
for sc in ("30_es_genus_table.py", "40_genus_inventories.py"):
    subprocess.run([sys.executable, str(HERE / "scripts" / sc), str(ROOT)], check=True, capture_output=True)
bad += [f"{f} is not what the scripts write" for f in files if (RES / f).read_text() != before[f]]
T = {r[0]: r[1:] for r in csv.reader(open(RES / "table2_counts.tsv"), delimiter="\t")}
V = {r["unit"]: r for r in csv.DictReader(open(RES / "venn_counts.tsv"), delimiter="\t")}
P = {r["site"]: r for r in csv.DictReader(open(RES / "permanova.tsv"), delimiter="\t")}
n = lambda x: f"{int(x):,}"; tex = (ROOT / "sections/03_results.tex").read_text()
pct = lambda x: f"{100 * float(x):.1f}\\%"
need = [f"ES genera (phyla) & {n(T['ES genera'][0])} ({T['ES phyla'][0]}) & {n(T['ES genera'][1])} ({T['ES phyla'][1]})",
        f"IC genera (phyla) & {T['IC genera'][0]} ({T['IC phyla'][0]}) & {T['IC genera'][1]} ({T['IC phyla'][1]})",
        f"EC genera (phyla) & {n(T['EC genera'][0])} ({T['EC phyla'][0]}) & {n(T['EC genera'][1])} ({T['EC phyla'][1]})",
        f"Genera shared between ES and EC & {T['ES and EC shared genera'][0]} & {T['ES and EC shared genera'][1]}",
        f"EC genera absent from ES & {T['EC genera absent from ES'][0]} & {T['EC genera absent from ES'][1]}",
        f"fraction of EC genera & {pct(T['EC-exclusive fraction'][0])} & {pct(T['EC-exclusive fraction'][1])}",
        f"ratio to ES genera & {T['EC enriched-genus ratio to ES'][0]} & {T['EC enriched-genus ratio to ES'][1]}",
        f"Halobacteriota genera, EC only & {T['Halobacteriota genera, EC only (absent from ES)'][0]} & {T['Halobacteriota genera, EC only (absent from ES)'][1]}",
        f"Desulfobacterota genera, EC only & {T['Desulfobacterota genera, EC only (absent from ES)'][0]} & {T['Desulfobacterota genera, EC only (absent from ES)'][1]}",
        f"Bacillota genera, EC only & {T['Bacillota genera, EC only (absent from ES)'][0]} & {T['Bacillota genera, EC only (absent from ES)'][1]}",
        f"Pseudomonadota genera, ES / EC & {T['Pseudomonadota genera, ES'][0]} / {T['Pseudomonadota genera, EC'][0]} & {T['Pseudomonadota genera, ES'][1]} / {T['Pseudomonadota genera, EC'][1]}",
        f"Actinomycetota genera, ES / EC & {T['Actinomycetota genera, ES'][0]} / {T['Actinomycetota genera, EC'][0]} & {T['Actinomycetota genera, ES'][1]} / {T['Actinomycetota genera, EC'][1]}",
        f"(${V['S59']['ES_EC']}$ at Site~59 and ${V['S60']['ES_EC']}$ at Site~60)"]
for s in ("S59", "S60"):
    p = P[s]; need.append(f"$R^{{2}}={float(p['permanova_R2']):.3f}$, $P={float(p['permanova_P']):.4f}$, PERMDISP $P={float(p['permdisp_P']):.3f}$ at Site~{s[1:]}")
bad += [f"manuscript lacks: {x}" for x in need if x not in tex]
print("\n".join(bad) if bad else f"part D: {len(need)} manuscript statements match the regenerated tables")
sys.exit(1 if bad else 0)
