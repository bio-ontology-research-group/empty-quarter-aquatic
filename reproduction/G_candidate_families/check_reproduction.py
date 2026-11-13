#!/usr/bin/env python3
"""Part G check: the family and linkage tables follow from the clustering, gene and gap tables, and the supplement
states the regenerated values. Exit 0 when all hold."""
import csv, subprocess, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; ROOT = HERE.parents[1]; RES = HERE / "results"
bad = []; files = ["npf_clusters.tsv", "recurring_families.tsv", "member_links.tsv", "summary.tsv"]
before = {f: (RES / f).read_text() for f in files}
subprocess.run([sys.executable, str(HERE / "scripts/30_context.py")], check=True, capture_output=True)
bad += [f"{f} is not what 30_context.py writes" for f in files if (RES / f).read_text() != before[f]]
S = {r["quantity"]: r["value"] for r in csv.DictReader(open(RES / "summary.tsv"), delimiter="\t")}
R = list(csv.DictReader(open(RES / "recurring_families.tsv"), delimiter="\t")); top = R[0]
tex = (ROOT / "sections/supplement.tex").read_text(); num = lambda v: f"{int(v):,}".replace(",", "{,}")
need = [f"${num(S['hypothetical or putative proteins'])}$ hypothetical or putative proteins", f"${S['isolate proteins in clusters']}$ isolate proteins matched",
        f"formed ${S['clusters with isolate proteins']}$ clusters, ${S['recurring families (>= 3 genomes)']}$ of which recurred",
        f"family \\texttt{{{top['family_id']}}}, recurred across ${top['n_genomes']}$ Site~59 isolate genomes",
        f"(${S['linked families, theme sulfur']}$ sulfur, ${S['linked families, theme osmolyte']}$ osmolyte, and ${S['linked families, theme nitrogen']}$ nitrogen)",
        f"${S['recurring families with at least half of members linked']}$ had at least half of their members",
        f"(${S['expected by chance, family linked as a unit (mean)']}$ families, $P={float(S['P (half of members, family as a unit)']):.2f}$)",
        f"($n = {S['recurring families (>= 3 genomes)']}$)"]
if not (top["s60_genomes"] == "0" and top["members_linked"] == top["n_members"] and top["linked_theme"] == "sulfur"): bad.append("top family changed")
words = {16: "Sixteen"}; n_any = int(S["recurring families with a linked member"])
if f"{words.get(n_any, n_any)} recurring families had a member within ten genes" not in tex: bad.append("supplement lacks the number of linked families")
bad += [f"supplement lacks: {x}" for x in need if x not in tex]
print("\n".join(bad) if bad else f"part G: {S['clusters with isolate proteins']} clusters, {len(R)} recurring families; Text S2 values match")
sys.exit(1 if bad else 0)
