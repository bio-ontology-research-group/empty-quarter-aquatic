#!/usr/bin/env python3
"""Replicon classification of the target genes and conjugation markers from 50_genomad_mobilome.sbatch.

Re-implementation of analyses-ibex/04_plasmid_hgt/intersect_targets.py with the same target-gene
rules (copied verbatim below), reading the geNomad outputs under $B_WORK/50_genomad/<catalog_key>/ and
the staged assemblies; additionally counts ConjScan-annotated (conjugation / T4SS) genes by contig
class and reports geNomad plasmid scores, topology and gene counts of the replicon contigs.

Usage: 52_genomad_summary.py --work B_WORK [--pkg PKG_ROOT] --out DIR
"""
import argparse, collections, csv, glob, json, os, re
from pathlib import Path

TARGETS = {
    "soxA": {"ko": {"K17222"}, "tigr": {"TIGR04484"}, "re": r"\bsox[\s_-]?A\b|sulfur[- ]oxidizing protein SoxA|L-cysteine S-thiosulfotransferase SoxA"},
    "soxB": {"ko": {"K17224"}, "tigr": {"TIGR04486"}, "re": r"\bsox[\s_-]?B\b|S-sulfosulfanyl-L-cysteine sulfohydrolase|sulfur[- ]oxidizing protein SoxB"},
    "soxX": {"ko": {"K17223"}, "tigr": set(), "re": r"\bsox[\s_-]?X\b|L-cysteine S-thiosulfotransferase SoxX"},
    "soxY": {"ko": {"K17226"}, "tigr": {"TIGR04488"}, "re": r"\bsox[\s_-]?Y\b|sulfur[- ]oxidizing protein SoxY"},
    "soxZ": {"ko": {"K17227"}, "tigr": {"TIGR04490"}, "re": r"\bsox[\s_-]?Z\b|sulfur[- ]oxidizing protein SoxZ"},
    "soxC": {"ko": {"K17225"}, "tigr": set(), "re": r"\bsox[\s_-]?C\b|sulfane dehydrogenase subunit SoxC"},
    "nifH": {"ko": {"K02588"}, "tigr": {"TIGR01287"}, "re": r"\bnif[\s_-]?H\b|nitrogenase iron protein|nitrogenase[- ]reductase"},
    "nifD": {"ko": {"K02586"}, "tigr": {"TIGR01282"}, "re": r"\bnif[\s_-]?D\b|nitrogenase molybdenum-iron protein alpha|nitrogenase alpha"},
    "nifK": {"ko": {"K02591"}, "tigr": {"TIGR01286"}, "re": r"\bnif[\s_-]?K\b|nitrogenase molybdenum-iron protein beta|nitrogenase beta"},
    # RuBisCO large subunit (form I rbcL/cbbL, form II cbbM, and form-III/IV RLPs).
    # geNomad's marker DB labels the large subunit with KO K08965 and Pfam PF02788
    # / TIGR03326 (RuBisCO_large_N domain), NOT KEGG's K01601. Accept both naming
    # schemes plus the canonical KOs, with description confirmation for Pfam/TIGRFAM.
    "rbcL": {"ko": {"K01601", "K01602", "K08965"},
             "tigr": {"TIGR01108", "TIGR02788", "TIGR02789", "TIGR03326"},
             "pf": {"PF00016", "PF02788"},
             "re": r"\b(rbcL|cbbL|cbbM)\b|ribulose[- ]bisphosphate carboxylase large|ribulose bisphosphate carboxylase large chain|RuBisCO[- ]like|ribulose[- ]1,5[- ]bisphosphate carboxylase"},
    # RuBisCO small subunit (rbcS) reported separately for context, not as the
    # autotrophy marker; large subunit is the functional/catalytic call.
    "rbcS": {"ko": {"K01602"}, "tigr": set(), "pf": {"PF00101", "PF12338"},
             "re": r"\b(rbcS|cbbS)\b|ribulose[- ]bisphosphate carboxylase small|ribulose bisphosphate carboxylase small subunit"},
}
# Backfill an empty 'pf' set for families that do not declare one.
for _t in TARGETS.values():
    _t.setdefault("pf", set())
TARGET_RES = {k: re.compile(v["re"], re.IGNORECASE) for k, v in TARGETS.items()}

def parse_summary(path):
    out = {}
    if path and os.path.exists(path):
        for r in csv.DictReader(open(path), delimiter="\t"):
            out[r["seq_name"]] = r
    return out

def fasta_lengths(path):
    L, n = {}, None
    for line in open(path):
        if line.startswith(">"):
            n = line[1:].split()[0]; L[n] = 0
        else:
            L[n] += len(line.strip())
    return L

ap = argparse.ArgumentParser()
ap.add_argument("--work", type=Path, required=True)
ap.add_argument("--pkg", type=Path, default=Path(__file__).resolve().parents[3])
ap.add_argument("--out", type=Path, required=True)
a = ap.parse_args()
gf = list(csv.DictReader(open(a.pkg / "data/genome_files.tsv"), delimiter="\t"))
rows, conj, contig_rows, missing = [], collections.Counter(), [], []
rep_kos, rep_conj = {}, {}
REPLICONS = {("MR60-2", "contig_3"), ("MR60-28", "contig_1"), ("EQ60_MAG03", "ctg1401"), ("EQ60_MAG40", "ctg8311")}
for g in gf:
    key = g["catalog_key"]; d = a.work / "50_genomad" / key
    genes = glob.glob(str(d / "*_annotate" / "*_genes.tsv"))
    if not genes:
        missing.append(key); continue
    pl = parse_summary(next(iter(glob.glob(str(d / "*_summary" / "*_plasmid_summary.tsv"))), None))
    vi = parse_summary(next(iter(glob.glob(str(d / "*_summary" / "*_virus_summary.tsv"))), None))
    L = fasta_lengths(a.work / "inputs/genomes" / f"{key}.fna")
    for c, n in L.items():
        cls = "plasmid" if c in pl else "virus" if c in vi else "chromosome"
        contig_rows.append({"genome": g["genome_id"], "site": g["site"], "contig": c, "length": n, "class": cls,
                            "plasmid_score": pl.get(c, {}).get("plasmid_score", "NA"),
                            "topology": pl.get(c, {}).get("topology", vi.get(c, {}).get("topology", "NA")),
                            "n_genes_genomad": pl.get(c, {}).get("n_genes", "NA"),
                            "conjugation_genes": pl.get(c, {}).get("conjugation_genes", "NA")})
    for r in csv.DictReader(open(genes[0]), delimiter="\t"):
        contig = r["gene"].rsplit("_", 1)[0]
        cls = "plasmid" if contig in pl else "virus" if contig in vi else "chromosome"
        if r.get("annotation_conjscan", "NA") not in ("NA", ""):
            conj[(g["site"], cls)] += 1
        if (g["genome_id"], contig) in REPLICONS:
            rep_kos.setdefault(g["genome_id"], set()).update(re.findall(r"K\d{5}", r["annotation_accessions"]))
            rep_conj[g["genome_id"]] = rep_conj.get(g["genome_id"], 0) + (r.get("annotation_conjscan", "NA") not in ("NA", ""))
        acc = r["annotation_accessions"]; desc = r["annotation_description"]
        acc_set = set(re.split(r"[;, ]+", acc)) if acc and acc != "NA" else set()
        for tgt, spec in TARGETS.items():
            dm = bool(desc and desc != "NA" and TARGET_RES[tgt].search(desc))
            if spec["ko"] & acc_set: ev = "KO"
            elif (spec["tigr"] & acc_set or spec["pf"] & acc_set) and dm: ev = "acc+description"
            elif dm and not acc_set: ev = "description"
            else: continue
            rows.append({"genome": g["genome_id"], "key": key, "source": g["genome_type"], "site": g["site"],
                         "target_gene": tgt, "gene_id": r["gene"], "contig_id": contig, "contig_class": cls,
                         "contig_len": L.get(contig, "NA"), "accessions": acc, "description": desc, "evidence": ev})
a.out.mkdir(parents=True, exist_ok=True)
for name, rr in (("target_gene_contig_class.tsv", rows), ("contig_classification.tsv", contig_rows)):
    with open(a.out / name, "w") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rr[0]), delimiter="\t"); w.writeheader(); w.writerows(rr)
fam = collections.Counter((r["target_gene"], r["contig_class"]) for r in rows)
rb = [r for r in rows if r["target_gene"] == "rbcL"]
res = {
    "genomes_with_genomad": len(gf) - len(missing), "missing": missing,
    "family_by_class": {f"{k[0]}:{k[1]}": v for k, v in sorted(fam.items())},
    "rbcL_copies": len(rb), "rbcL_genomes": len({r["genome"] for r in rb}),
    "rbcL_genomes_by_site": dict(collections.Counter(site for _, site in {(r["genome"], r["site"]) for r in rb})),
    "rbcL_plasmid": sorted({(r["genome"], r["contig_id"], r["contig_len"]) for r in rb if r["contig_class"] == "plasmid"}),
    "rbcL_site59_genomes": sorted({r["genome"] for r in rb if r["site"] == "S59"}),
    "rbcL_site59_classes": dict(collections.Counter(r["contig_class"] for r in rb if r["site"] == "S59")),
    "sox_core_copies": sum(v for (t, c), v in fam.items() if t in ("soxA", "soxB", "soxX", "soxY", "soxZ")),
    "sox_core_chromosomal": sum(v for (t, c), v in fam.items() if t in ("soxA", "soxB", "soxX", "soxY", "soxZ") and c == "chromosome"),
    "nifDK_by_class": {f"{t}:{c}": v for (t, c), v in fam.items() if t in ("nifD", "nifK")},
    "conjscan_genes_by_site_class": {f"{s}:{c}": v for (s, c), v in sorted(conj.items())},
    "conjscan_genes_total": sum(conj.values()),
    "conjscan_genes_plasmid": sum(v for (s, c), v in conj.items() if c == "plasmid"),
    "conjscan_genes_chromosome": sum(v for (s, c), v in conj.items() if c == "chromosome"),
    "replicon_contigs": [r for r in contig_rows if (r["genome"], r["contig"]) in REPLICONS],
}
ver = sorted({m for f in glob.glob(str(a.work / "50_genomad" / "*" / "*_summary.log")) for m in re.findall(r"geNomad summary \(v([\d.]+)\)", open(f).read())})
(a.out / "genomad_version.json").write_text(json.dumps({"version": ",".join(ver)}) + "\n")
three = [rep_kos.get(x, set()) for x in ("MR60-2", "MR60-28", "EQ60_MAG03")]
(a.out.parent / "replicon").mkdir(parents=True, exist_ok=True)
(a.out.parent / "replicon" / "replicon_genomad_kos.json").write_text(json.dumps({
    "kos_per_replicon": {k: len(v) for k, v in rep_kos.items()}, "shared_three": len(set.intersection(*three)),
    "conjscan_contig3": rep_conj.get("MR60-2", 0), "conjscan_per_replicon": rep_conj}, indent=1) + "\n")
(a.out / "genomad_summary.json").write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps({k: v for k, v in res.items() if k != "missing"}, indent=1))
