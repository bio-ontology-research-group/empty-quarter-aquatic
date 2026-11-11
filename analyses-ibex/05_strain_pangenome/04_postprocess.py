#!/usr/bin/env python3
"""Post-process roary gene_presence_absence.csv per genus.

For each genus, classify target gene families as CORE (present in >=95% of
genus genomes) vs ACCESSORY, and report site distribution (S59/S60) of
the genomes carrying each.

Target functions, matched on roary 'Gene' name OR 'Annotation' (prokka product):
  - DNA-damage tolerance / translesion synthesis: umuC, umuD, dinB (PolIV),
    recA, lexA, polB, imuA/imuB
  - Osmoadaptation: ectA/ectB/ectC/ectD (ectoine), betaine (betA/betB/betI/
    betT, proU/proVWX, opuA-E, glycine betaine), Na+/H+ antiporters
    (nhaA/nhaB/nhaC/nhaD/mnhA-G/mrpA-G, shaA-G)
  - Secondary metabolite / BGC: NRPS, PKS, siderophore/metallophore, terpene,
    ectoine synthase (also osmo), bacteriocin (matched loosely on product)

Outputs <genus>_function_summary.tsv with columns:
  genus, category, query, gene, annotation, n_present, n_total, pct, core_or_accessory,
  n_S59, n_S60, genomes
"""
import csv, sys, os, re, glob

import os
for _v in ('EQ_WORK_DIR',):
    if _v not in os.environ:
        raise SystemExit(f"set environment variable {_v} (see analyses-ibex/env.example.sh)")
BASE = os.path.expandvars("${EQ_WORK_DIR}/05_strain_pangenome")
TARGETS = os.path.join(BASE, "target_genomes.tsv")
CORE_CUTOFF = 0.95

# (category, query_label, regex on gene name, regex on annotation/product)
PATTERNS = [
    ("translesion", "umuC",        r"^umuC", r"\bumuC\b|UmuC|error-prone.*polymerase.*UmuC|translesion.*UmuC"),
    ("translesion", "umuD",        r"^umuD", r"\bumuD\b|UmuD"),
    ("translesion", "dinB_polIV",  r"^dinB", r"\bdinB\b|DNA polymerase IV|polymerase.*\bIV\b"),
    ("translesion", "imuAB",       r"^imu",  r"\bimuA\b|\bimuB\b"),
    ("translesion", "recA",        r"^recA", r"\brecA\b|protein RecA"),
    ("translesion", "lexA",        r"^lexA", r"\blexA\b|LexA repressor"),
    ("chrom_cond",  "mukBEF",      r"^muk",  r"\bmukB\b|\bmukE\b|\bmukF\b|chromosome partition.*Muk"),
    ("osmo_ectoine","ectA",        r"^ectA", r"\bectA\b|diaminobutyrate.*acetyltransferase|L-2,4-diaminobutyric acid acetyltransferase"),
    ("osmo_ectoine","ectB",        r"^ectB", r"\bectB\b|diaminobutyrate.*transaminase|aminotransferase.*ectoine"),
    ("osmo_ectoine","ectC",        r"^ectC", r"\bectC\b|ectoine synthase|L-ectoine synthase"),
    ("osmo_ectoine","ectD",        r"^ectD", r"\bectD\b|ectoine hydroxylase|ectoine dioxygenase"),
    ("osmo_betaine","betABIT",     r"^bet[ABIT]", r"\bbetA\b|\bbetB\b|\bbetI\b|\bbetT\b|choline dehydrogenase|betaine aldehyde|glycine betaine"),
    ("osmo_betaine","proU_opu",    r"^(proU|proV|proW|proX|opu)", r"\bproU\b|\bproV\b|\bproW\b|\bproX\b|\bopuA\b|\bopuB\b|\bopuC\b|\bopuD\b|\bopuE\b|glycine betaine.*transport|betaine.*ABC transporter"),
    ("osmo_antiport","nhaAB",      r"^nha", r"\bnhaA\b|\bnhaB\b|\bnhaC\b|\bnhaD\b|Na\(\?:\\+\)?/H\(\?:\\+\)? antiporter|sodium.{0,5}proton antiporter"),
    ("osmo_antiport","mnh_mrp_sha",r"^(mnh|mrp|sha)", r"\bmnh[A-G]\b|\bmrp[A-G]\b|\bsha[A-G]\b|multicomponent.*antiporter|Na\+/H\+ antiporter subunit"),
    ("bgc_nrps_pks","nrps_pks",    r"$^", r"nonribosomal peptide|polyketide synthase|\bNRPS\b|\bPKS\b|condensation domain"),
    ("bgc_sidero", "siderophore",  r"$^", r"siderophore|enterobactin|aerobactin|yersiniabactin|pyoverdine|vibrioferrin|TonB-dependent siderophore|ferric.*siderophore receptor"),
    ("bgc_terpene","terpene",      r"$^", r"squalene|phytoene|terpene|carotenoid|hopene|isoprenoid synthase"),
]

def load_targets():
    genus_site = {}  # genus -> {genome: site}
    with open(TARGETS) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 5: continue
            key, genome, src, site, genus = p[:5]
            genus_site.setdefault(genus, {})[genome] = site
    return genus_site

def process_genus(genus, genome_site):
    csvf = os.path.join(BASE, genus, "roary", "gene_presence_absence.csv")
    if not os.path.exists(csvf):
        print(f"[skip] no roary csv for {genus}: {csvf}", file=sys.stderr)
        return []
    rows_out = []
    with open(csvf, newline="") as fh:
        reader = csv.reader(fh)
        header = next(reader)
        # roary fixed cols 0..13; genome columns start at 14
        gcols = header[14:]
        total = len(gcols)
        for row in reader:
            gene = row[0]
            annot = row[2] if len(row) > 2 else ""
            present_genomes = []
            for i, cell in enumerate(row[14:14+len(gcols)]):
                if cell.strip():
                    present_genomes.append(gcols[i])
            for cat, label, gre, are in PATTERNS:
                hit = False
                if gre != r"$^" and re.search(gre, gene, re.I):
                    hit = True
                elif re.search(are, annot, re.I):
                    hit = True
                if not hit:
                    continue
                n = len(present_genomes)
                pct = n/total if total else 0
                cls = "core" if pct >= CORE_CUTOFF else "accessory"
                s59 = sum(1 for g in present_genomes if genome_site.get(g) == "S59")
                s60 = sum(1 for g in present_genomes if genome_site.get(g) == "S60")
                rows_out.append([genus, cat, label, gene, annot, n, total,
                                 f"{pct:.3f}", cls, s59, s60,
                                 ";".join(present_genomes)])
    return rows_out

def main():
    genus_site = load_targets()
    allrows = []
    for genus in ["Salinivibrio","Halomonas","Vreelandella","Idiomarina","Marinobacter"]:
        if genus not in genus_site: continue
        rows = process_genus(genus, genus_site[genus])
        out = os.path.join(BASE, genus, f"{genus}_function_summary.tsv")
        hdr = ["genus","category","query","gene","annotation","n_present","n_total",
               "pct","core_or_accessory","n_S59","n_S60","genomes"]
        with open(out, "w") as fh:
            fh.write("\t".join(hdr)+"\n")
            for r in rows:
                fh.write("\t".join(str(x) for x in r)+"\n")
        print(f"{genus}: {len(rows)} target gene-family hits -> {out}")
        allrows.extend(rows)
    # combined
    comb = os.path.join(BASE, "ALL_function_summary.tsv")
    with open(comb, "w") as fh:
        fh.write("\t".join(["genus","category","query","gene","annotation","n_present",
                            "n_total","pct","core_or_accessory","n_S59","n_S60","genomes"])+"\n")
        for r in allrows:
            fh.write("\t".join(str(x) for x in r)+"\n")
    print(f"combined -> {comb} ({len(allrows)} rows)")

if __name__ == "__main__":
    main()
