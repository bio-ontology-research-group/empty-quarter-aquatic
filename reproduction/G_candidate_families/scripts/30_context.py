#!/usr/bin/env python3
"""Gene-context linkage of the recurring candidate families (Text S2, Table S14 part B).
A family is recurring when its isolate proteins come from at least three genomes. A member is linked to a theme
when a gene annotated to that theme lies within 10 genes on the same contig and the theme is gap-flagged in the
metabolic model of that genome. The same test on randomly drawn hypothetical proteins gives the expectation.
Inputs and outputs are in ../results. usage: 30_context.py"""
import csv, gzip, collections, random, statistics, os, sys
from pathlib import Path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from themes import theme_of_gene
RES = Path(__file__).resolve().parents[1] / "results"; ROOT = Path(__file__).resolve().parents[3]
WINDOW, NPERM, SEED = 10, 10000, 20261012
site = {r["catalog_key"]: r["site"] for r in csv.DictReader(open(ROOT / "data/genome_files.tsv"), delimiter="\t")}
gap = collections.defaultdict(set)
for r in csv.DictReader(open(RES / "gap_themes.tsv"), delimiter="\t"):
    if r["gap_flagged"] == "1": gap[r["genome"]].add(r["theme"])
# gene order and theme of every gene
genes = collections.defaultdict(list)
for r in csv.DictReader(gzip.open(RES / "prokka_genes.tsv.gz", "rt"), delimiter="\t"):
    genes[r["genome"], r["contig"]].append((int(r["start"]), r["locus_tag"], theme_of_gene(r["gene"], r["product"]), r["gene"], r["product"]))
links = {}   # (genome, locus) -> {theme: (distance, anchor gene, anchor product)}
hypo = collections.defaultdict(list)
for (g, c), L in genes.items():
    L.sort()
    for i, (_, lt, _, _, prod) in enumerate(L):
        best = {}
        for j in range(max(0, i - WINDOW), min(len(L), i + WINDOW + 1)):
            th = L[j][2]
            if j != i and th and th in gap[g] and (th not in best or abs(j - i) < best[th][0]): best[th] = (abs(j - i), L[j][3], L[j][4])
        links[g, lt] = best
        if "hypothetical" in prod.lower() or "putative" in prod.lower(): hypo[g].append(lt)
# clusters: isolate proteins are named <genome key>|<locus tag>; all other members are reference sequences
fam = {}
with open(RES / "npf_clusters.tsv", "w") as o:
    o.write("family_id\tisolate_proteins\treference_sequences\treference_families\n")
    for i, line in enumerate(open(RES / "mcl_clusters_all2npfam2.0.txt")):
        p = line.rstrip("\n").split("\t"); iso = [x for x in p if x.split("|", 1)[0] in site]; ref = [x for x in p if x.split("|", 1)[0] not in site]
        rf = ";".join(sorted({x.rsplit("|", 1)[-1] for x in ref}))
        o.write(f"NPF{i:04d}\t{';'.join(iso)}\t{len(ref)}\t{rf}\n")
        if iso: fam[f"NPF{i:04d}"] = ([tuple(x.split("|", 1)) for x in iso], rf)
rec = {f: v for f, v in fam.items() if len({g for g, _ in v[0]}) >= 3}
def dominant(mem):
    t = collections.defaultdict(set)
    for g, lt in mem:
        for th in links.get((g, lt), {}): t[th].add((g, lt))
    if not t: return None, 0, 0
    b = max(sorted(t), key=lambda x: len(t[x])); return b, len(t[b]), len(set().union(*t.values()))
rows = []
with open(RES / "member_links.tsv", "w") as o:
    o.write("family_id\tgenome\tlocus_tag\ttheme\tdistance_genes\tanchor_gene\tanchor_product\n")
    for f, (mem, _) in sorted(rec.items()):
        for g, lt in mem:
            for th, (d, ag, ap) in sorted(links.get((g, lt), {}).items()): o.write(f"{f}\t{g}\t{lt}\t{th}\t{d}\t{ag}\t{ap}\n")
for f, (mem, reff) in rec.items():
    gs = sorted({g for g, _ in mem}); th, nb, nl = dominant(mem)
    rows.append(dict(family_id=f, n_genomes=len(gs), n_members=len(mem), s59_genomes=sum(site[g] == "S59" for g in gs),
                     s60_genomes=sum(site[g] == "S60" for g in gs), linked_theme=th or "none", members_linked=nb,
                     fraction_members_linked=f"{nb/len(mem):.3f}", reference_families=reff, genomes=";".join(gs)))
rows.sort(key=lambda r: (-(r["linked_theme"] != "none"), -float(r["fraction_members_linked"]), -r["n_genomes"], r["family_id"]))
with open(RES / "recurring_families.tsv", "w") as o:
    w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
# expectation: replace every member by a random hypothetical protein of the same genome
rnd = random.Random(SEED); obs_any = sum(r["linked_theme"] != "none" for r in rows)
obs_major = sum(r["linked_theme"] != "none" and float(r["fraction_members_linked"]) >= 0.5 for r in rows)
null_any, null_major = [], []
for _ in range(NPERM):
    a = m = 0
    for f, (mem, _) in rec.items():
        th, nb, nl = dominant([(g, rnd.choice(hypo[g])) for g, _ in mem])
        a += th is not None; m += th is not None and nb / len(mem) >= 0.5
    null_any.append(a); null_major.append(m)
p = lambda obs, null: (1 + sum(x >= obs for x in null)) / (1 + len(null))
# second expectation: the members of a family share one conserved neighbourhood, so the family is linked or not as a unit,
# with the probability that a hypothetical protein of its genomes is linked
rate = {g: sum(bool(links[g, lt]) for lt in hypo[g]) / len(hypo[g]) for g in hypo}
pf = [statistics.mean(rate[g] for g, _ in mem) for mem, _ in rec.values()]
null_unit = [sum(rnd.random() < x for x in pf) for _ in range(NPERM)]
allh = [(g, lt) for g in hypo for lt in hypo[g]]
themes = collections.Counter(r["linked_theme"] for r in rows if r["linked_theme"] != "none")
S = [("isolate genomes with a gap table", len(gap)), ("isolate genomes with annotation", len({g for g, _ in genes})),
     ("hypothetical or putative proteins", len(allh)), ("clusters with isolate proteins", len(fam)),
     ("isolate proteins in clusters", sum(len(v[0]) for v in fam.values())), ("recurring families (>= 3 genomes)", len(rec)),
     ("member proteins of recurring families", sum(len(v[0]) for v in rec.values())),
     ("genomes with a recurring family", len({g for v in rec.values() for g, _ in v[0]})),
     ("hypothetical proteins within 10 genes of a gap-flagged theme gene (%)", f"{100*sum(bool(links[x]) for x in allh)/len(allh):.1f}"),
     ("recurring families with a linked member", obs_any), ("expected by chance (mean)", f"{statistics.mean(null_any):.1f}"),
     ("permutation P (linked member)", f"{p(obs_any, null_any):.4f}"),
     ("recurring families with at least half of members linked", obs_major), ("expected by chance, half of members (mean)", f"{statistics.mean(null_major):.1f}"),
     ("permutation P (half of members)", f"{p(obs_major, null_major):.4f}"),
     ("expected by chance, family linked as a unit (mean)", f"{statistics.mean(null_unit):.1f}"),
     ("P (half of members, family as a unit)", f"{p(obs_major, null_unit):.4f}")] + [(f"linked families, theme {t}", n) for t, n in sorted(themes.items())]
with open(RES / "summary.tsv", "w") as o:
    o.write("quantity\tvalue\n"); o.writelines(f"{k}\t{v}\n" for k, v in S)
print(open(RES / "summary.tsv").read())
