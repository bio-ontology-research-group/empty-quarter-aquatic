#!/usr/bin/env python3
"""Recompute comparison.tsv for part C (metabolic models, cross-feeding, structural annotation)
from the files in results/ and exit non-zero on unexpected differences.

usage: python3 check_reproduction.py [--write]   (Python >= 3.8, standard library only)

Three value sets are computed for every manuscript quantity:
  original_output   the archived output of the original run (results/original_outputs/,
                    plus the package copies in ../../analyses-ibex/ and ../../provenance/)
  reproduced        re-execution of the original scripts on the shipped models
                    (results/rerun_shipped/); for structural quantities the re-run on the sample
  reproduced_rebuilt  the same scripts on the models rebuilt with gapsmith and the current gapseq sequence
                    database (results/rerun_rebuilt/)
  reproduced_rebuilt_pkgseq_db  the same scripts on models rebuilt against the sequence database shipped in the
                    gapseq-1.4.0 conda package, the closest available state to the database of the original run
                    (results/rerun_rebuilt_pkgseq/)
Status per value: reproduced | reproduced within tolerance (tolerance stated) | differs | not re-run.
Expected (documented) non-reproduced statuses are listed in expected_differences.tsv; any status that
does not match its expectation (or an unlisted 'differs') makes the script exit 1.
--write rewrites comparison.tsv; without it the freshly computed table is compared with the file.
"""
import csv, json, os, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
PKG = os.path.normpath(os.path.join(HERE, "..", ".."))
SETS = {"orig": os.path.join(RES, "original_outputs"),
        "shipped": os.path.join(RES, "rerun_shipped"),
        "rebuilt": os.path.join(RES, "rerun_rebuilt"),
        "pkg": os.path.join(RES, "rerun_rebuilt_pkgseq")}

PF02788_S60 = ["41_MR60-2", "14_MR60-28", "METAMDBG-CONCOCT-60-WR1_4", "METAMDBG-MetaBAT2-60-MD1.18",
               "METAMDBG-MetaBAT2-60-MD1.9", "FLYE-CONCOCT-60-BF1_28", "FLYE-CONCOCT-60-BF1_37_sub",
               "FLYE-MaxBin2-60-BF1.002", "METAMDBG-MaxBin2-60-BF1.006", "METAMDBG-MetaBAT2-60-BF1.13",
               "METAMDBG-MetaBAT2-60-BF1.14"]  # analyses-ibex/04_plasmid_hgt/target_gene_contig_class.tsv (rbcL, S60)
MR59_10 = "37_MR59-10_bin1"


def tsv(p):
    if not os.path.exists(p):
        return None
    with open(p, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def path(s, *a):
    return os.path.join(SETS[s], *a)


# ---------------------------------------------------------------- loaders
def dem(s):
    rows = tsv(path(s, "scavenging", "dem123.tsv"))
    return None if rows is None else [r for r in rows if r["ok"] != MR59_10]  # 210-genome basis


def scav(s):
    rows = tsv(path(s, "scavenging", "fba_scav2.tsv"))
    return None if rows is None else [r for r in rows if r["outkey"] != MR59_10]


def homol(s):
    rows = tsv(path(s, "homology.tsv")) if s != "orig" else None
    return None if rows is None else [r for r in rows if r["key"] != MR59_10]


def cnt(rows, col, site=None):
    return sum(1 for r in rows if r[col] == "1" and (site is None or r["site"] == site))


def nsite(rows, site, key="site"):
    return len({(r.get("ok") or r.get("outkey")) for r in rows if r[key] == site})


def frac(a, b, d=3):
    return f"{a / b:.{d}f}"


# ---------------------------------------------------------------- quantity functions
def q_nmodels(s):
    d = dem(s)
    return None if d is None else f"{len(d)} ({nsite(d, 'S59')} S59, {nsite(d, 'S60')} S60)"


def q_dem_pair(col, den59=None):
    def f(s):
        d = dem(s)
        if d is None:
            return None
        return f"{cnt(d, col, 'S59')}/{den59 or nsite(d, 'S59')} vs {cnt(d, col, 'S60')}/{nsite(d, 'S60')}"
    return f


def q_dem_prev(col, den59):
    def f(s):
        d = dem(s)
        if d is None:
            return None
        return f"{frac(cnt(d, col, 'S59'), den59)} / {frac(cnt(d, col, 'S60'), nsite(d, 'S60'))}"
    return f


def q_dem_pct(col):
    def f(s):
        d = dem(s)
        if d is None:
            return None
        return (f"{100 * cnt(d, col, 'S59') / nsite(d, 'S59'):.1f}% / "
                f"{100 * cnt(d, col, 'S60') / nsite(d, 'S60'):.1f}%")
    return f


def q_dem_total(col):
    def f(s):
        d = dem(s)
        return None if d is None else str(cnt(d, col))
    return f


def q_dem_list(col):
    def f(s):
        d = dem(s)
        return None if d is None else ";".join(sorted(r["ok"] for r in d if r[col] == "1"))
    return f


def q_altfix(s):
    d = dem(s)
    if d is None:
        return None
    marks = sorted({m.split("(")[0] for r in d for m in r["alt_fix"].split(";") if m != "-"})
    return "markers: " + ",".join(marks)


def q_pf_sox(s):
    d = dem(s)
    if d is None:
        return None
    D = {r["ok"]: r for r in d}
    return f"{sum(D[k]['sox_inmodel'] == '1' for k in PF02788_S60 if k in D)}/{len(PF02788_S60)}"


def q_scav_any(s):
    r = scav(s)
    if r is None:
        return None
    out = []
    for site in ("S59", "S60"):
        tot = {x["outkey"] for x in r if x["site"] == site}
        hit = {x["outkey"] for x in r if x["site"] == site and x["flux_triggered"] == "1"
               and x["category"] not in ("sulfoacetaldehyde", "sulfoacetate")}
        out.append(f"{len(hit)}/{len(tot)} ({100 * len(hit) / len(tot):.1f}%)")
    return " vs ".join(out)


def q_scav_cat(cat, key):
    def f(s):
        r = scav(s)
        if r is None:
            return None
        out = []
        for site in ("S59", "S60"):
            tot = {x["outkey"] for x in r if x["site"] == site}
            hit = {x["outkey"] for x in r if x["site"] == site and x["category"] == cat and x[key] == "1"}
            out.append(f"{len(hit)}/{len(tot)} ({100 * len(hit) / len(tot):.1f}%)")
        return " vs ".join(out)
    return f


def q_scav_pct(cat, key):
    """Site percentages rounded to whole percent, as stated in the manuscript."""
    def f(s):
        r = scav(s)
        if r is None:
            return None
        out = []
        for site in ("S59", "S60"):
            tot = {x["outkey"] for x in r if x["site"] == site}
            hit = {x["outkey"] for x in r if x["site"] == site and x["category"] == cat and x[key] == "1"}
            out.append(f"{round(100 * len(hit) / len(tot))}%")
        return " vs ".join(out)
    return f


def q_scav_n(cat, key):
    def f(s):
        r = scav(s)
        if r is None:
            return None
        return " vs ".join(str(len({x["outkey"] for x in r if x["site"] == site and x["category"] == cat and x[key] == "1"}))
                           for site in ("S59", "S60"))
    return f


def q_cyst_class(cls):
    def f(s):
        r = scav(s)
        if r is None:
            return None
        out = []
        for site in ("S59", "S60"):
            tot = {x["outkey"] for x in r if x["site"] == site and x["class"] == cls}
            hit = {x["outkey"] for x in r if x["site"] == site and x["class"] == cls
                   and x["category"] == "cysteate" and x["flux_triggered"] == "1"}
            out.append(f"{round(100 * len(hit) / len(tot))}%")
        return " vs ".join(out)
    return f


def q_homol(col):
    def f(s):
        h = homol(s)
        return None if h is None else str(sum(1 for r in h if r[col] == "1"))
    return f


# --- SMETANA
GROUPS = [("S59__saltcrust_soil", "global"), ("S59__sediment", "v2"), ("S59__soil", "v2"),
          ("S59__surfacewater", "global"), ("S60__biofilm", "v2"), ("S60__sediment", "global"),
          ("S60__surfacewater", "global")]


def mro(s, g, how):
    """MRO as reported: the growth-screened recovery (recover_mro_v2) where the full community gave n/a,
    otherwise the full-community global value."""
    if how == "v2":
        r = tsv(path(s, "smetana", f"{g}_global_mro_v2.tsv"))
        if r:
            return float(r[0]["mro"]), int(r[0]["size_used"]), int(r[0]["n_total"])
    r = tsv(path(s, "smetana", f"{g}_global.tsv"))
    if not r or r[0]["mro"] in ("n/a", "None", ""):
        return None
    n = len({l.strip() for l in open(path("orig", "smetana", f"members__global__{g}.tsv")) if l.strip()})
    return float(r[0]["mro"]), n, n


def q_mro(g, how):
    def f(s):
        v = mro(s, g, how)
        return None if v is None else f"{v[0]:.3f} (scored {v[1]} of {v[2]})"
    return f


def q_mro_range(s):
    vals = [mro(s, g, h) for g, h in GROUPS]
    if any(v is None for v in vals):
        return None
    m = [v[0] for v in vals]
    return f"{min(m):.3f}-{max(m):.3f}"


NAMES = {}


def names():
    if not NAMES:
        for r in tsv(os.path.join(RES, "compound_names.tsv")) or []:
            NAMES[r["compound"]] = r["name"]
    return NAMES


def genus():
    g = {}
    for r in tsv(os.path.join(PKG, "analyses-ibex", "crosswalk.tsv")):
        g[r["catalog_key"]] = r["gtdb_taxon"].split()[0]
    return g


def q_donors(s):
    """Receivers (genus) and compounds with SMETANA >= 0.10 from donors MR60-2 / MR60-28 in the
    ten-genome focal community (focal_s60_DoL_genera)."""
    r = tsv(path(s, "smetana", "focal_s60_DoL_genera_detailed.tsv"))
    if r is None:
        return None
    G, N = genus(), names()
    rec, comp = set(), set()
    for x in r:
        don = x["donor"].replace("-filled", "")
        if don in ("41_MR60-2", "14_MR60-28") and float(x["smetana"]) >= 0.10:
            rec.add(G.get(x["receiver"].replace("-filled", ""), "?"))
            comp.add(N.get(x["compound"], x["compound"]))
    return "receivers: " + ",".join(sorted(rec)) + "; compounds: " + ",".join(sorted(comp))


def q_heme_cys_donors(s):
    r = tsv(path(s, "smetana", "focal_s60_DoL_genera_detailed.tsv"))
    if r is None:
        return None
    out = sorted({f"{x['compound'].replace('M_', '').replace('_e0', '')}:{x['donor'].replace('-filled', '')}->{x['receiver'].replace('-filled', '')}"
                  for x in r if x["compound"] in ("M_cpd00028_e0", "M_cpd00084_e0") and float(x["smetana"]) >= 0.10})
    return ";".join(out) if out else "none"


def q_focal_genera(s):
    m = os.path.join(SETS[s], "smetana", "members__focal_s60_DoL_genera.tsv")
    if not os.path.exists(m):
        return None
    G = genus(); c = defaultdict(int)
    for k in open(m):
        if k.strip():
            c[G.get(k.strip(), "?")] += 1
    return ",".join(f"{g} {n}" for g, n in sorted(c.items()))


def q_focal_genera_set(s):
    v = q_focal_genera(s)
    return None if v is None else ",".join(x.split()[0] for x in v.split(","))


def q_claimed_pairs(s):
    """Claimed donations (03_results.tex:239): MR60-2 and MR60-28 donate L-proline to both Hydrogenophaga MAGs and
    L-proline, Fe2+ and L-tryptophan to co-occurring Allorhizobium genomes (SMETANA >= 0.10)."""
    r = tsv(path(s, "smetana", "focal_s60_DoL_genera_detailed.tsv"))
    if r is None:
        return None
    G, N = genus(), names()
    got = defaultdict(set)
    for x in r:
        d = x["donor"].replace("-filled", ""); rc = x["receiver"].replace("-filled", "")
        if d in ("41_MR60-2", "14_MR60-28") and float(x["smetana"]) >= 0.10:
            got[(d, N.get(x["compound"], x["compound"]))].add(rc)
    hyd = {"FLYE-CONCOCT-60-BF1_37_sub", "FLYE-MaxBin2-60-BF1.002"}
    missing = []
    for d in ("41_MR60-2", "14_MR60-28"):
        if not hyd <= got[(d, "L-Proline")]:
            missing.append(f"{d} L-Proline->Hydrogenophaga")
        for c in ("L-Proline", "Fe2+", "L-Tryptophan"):
            if not any(G.get(x) == "Allorhizobium" for x in got[(d, c)]):
                missing.append(f"{d} {c}->Allorhizobium")
    return "all claimed donations present" if not missing else "missing: " + ";".join(missing)


def q_detailed_rows(s):
    tot = 0
    for f in ("focal_s60_DoL_genera_detailed.tsv", "focal_s60_biofilm_DoL_detailed.tsv", "focal_s60_surfacewater_DoL_detailed.tsv"):
        r = tsv(path(s, "smetana", f))
        if r is None:
            return None
        tot += sum(1 for x in r if float(x["smetana"]) >= 0.10)
    return str(tot)


# --- dark-matter context (model-gap linkage)
def dmdir(s):
    return (os.path.join(PKG, "analyses-ibex", "11_darkmatter_context") if s == "orig"
            else path(s, "darkmatter"))


def q_dm(kind):
    def f(s):
        r = tsv(os.path.join(dmdir(s), "stage4_ranked_families.tsv"))
        if r is None:
            return None
        if kind == "recurring":
            return str(len(r))
        linked = [x for x in r if x.get("linked_pathway_theme", x.get("best_theme", "none")) not in ("none", "")]
        if kind == "linked":
            return str(len(linked))
        if kind == "sulfur":
            return str(sum(1 for x in linked if x.get("linked_pathway_theme", x.get("best_theme")) == "sulfur"))
        if kind == "top":
            t = max(r, key=lambda x: float(x["score"]))
            return f"{t['family_id']} {t['n_genomes']} genomes S59 {t['s59_genomes']}"
    return f


# --- structural annotation (archive QC and re-run on the sample)
def struct_json(name):
    p = os.path.join(RES, "struct", name)
    return json.load(open(p)) if os.path.exists(p) else None


def q_struct_qc(src, subset, field):
    def f(s):
        if s in ("rebuilt", "pkg"):
            return None
        if s == "orig":
            j = json.load(open(os.path.join(PKG, "provenance", "review-loop", "07-revision-round3", "structural-qc", "summary.json")))
        else:
            j = struct_json("qc_summary.json")
            if j is None:
                return None
        for x in j["summaries"]:
            if x["source"] == src and x["subset"] == subset:
                v = x[field]
                if field == "mean_length":
                    return f"{float(v):.1f}"
                return str(int(v)) if float(v).is_integer() else str(v)
    return f


def q_struct_len_excl_stop(subset, field):
    def f(s):
        if s != "shipped":
            return None
        r = tsv(os.path.join(RES, "struct", "length_stop_check.tsv"))
        if r is None:
            return None
        for x in r:
            if x["subset"] == subset:
                v = float(x[field])
                return str(int(v)) if v.is_integer() else str(v)
    return f


def q_struct_map(src, field):
    def f(s):
        if s in ("rebuilt", "pkg"):
            return None
        if s == "orig":
            j = json.load(open(os.path.join(PKG, "provenance", "review-loop", "07-revision-round3", "structural-qc", "summary.json")))
        else:
            j = struct_json("qc_summary.json")
            if j is None:
                return None
        return str(j["mapping_checks"][src][field])
    return f


def q_struct_rerun(subset, field, denom="n"):
    def f(s):
        if s != "shipped":
            return None
        r = tsv(os.path.join(RES, "struct", "compare", "summary.tsv"))
        if r is None:
            return None
        for x in r:
            if x["subset"] == subset:
                return f"{x[field]}/{x[denom]}"
        return None
    return f


def q_cluster(t):
    def f(s):
        if s != "shipped":
            return None
        r = tsv(os.path.join(RES, "struct", "cluster_counts.tsv"))
        if r is None:
            return None
        for x in r:
            if x["set"] == t:
                return x["representatives"]
    return f


def q_prefix(src):
    def f(s):
        if s != "shipped":
            return None
        j = struct_json("archive_checks.json")
        if j is None:
            return None
        return f"{j[src]['genome_prefixes']} prefixes, {len(j[src]['prefixes_not_catalogue_keys'])} not catalogue keys"
    return f


# --- model reconstruction
def mc(s="rebuilt"):
    return tsv(os.path.join(RES, "models", "model_comparison.tsv" if s == "rebuilt" else "model_comparison_pkg.tsv"))


def q_rebuild(kind):
    def f(s):
        if s not in ("rebuilt", "pkg"):
            return None
        r = mc(s)
        if r is None:
            return None
        r210 = [x for x in r if x["key"] != MR59_10]
        if kind == "built":
            return f"{sum(int(x['rebuilt_present']) for x in r210)} of {len(r210)}"
        if kind == "identical":
            return (f"{sum(x['status'] in ('identical_bytes', 'identical_content') for x in r210)} identical, "
                    f"{sum(x['status'] == 'different' for x in r210)} different")
        if kind == "mr59_10":
            x = [y for y in tsv(os.path.join(RES, "models", "rebuild_runs.tsv" if s == "rebuilt" else "rebuild_runs_pkgseq.tsv")) or [] if y["key"] == MR59_10]
            if not x:
                return None
            x = x[0]
            return ("model built" if x["rc"] == "0" and x["final_growth"] else "no model") + (
                f" (gapsmith final growth {x['final_growth']})" if x["final_growth"] else "")
    return f


def q_version(field):
    def f(s):
        if s != "shipped":
            return None
        for r in tsv(os.path.join(HERE, "versions.tsv")) or []:
            if r["component"] == field:
                return r["version"]
    return f


def const(v):
    return lambda s: v if s == "orig" else None


def H(b):
    return None if b is None else ("holds" if b else "does not hold")


def site_counts(s, col):
    d = dem(s)
    return None if d is None else (cnt(d, col, "S59"), nsite(d, "S59"), cnt(d, col, "S60"), nsite(d, "S60"))


def q_qual(kind):
    def f(s):
        if kind in ("cbb_s60_only", "nif_s60_only"):
            c = site_counts(s, "cbb_competent" if kind == "cbb_s60_only" else "nif_flux_capable")
            return None if c is None else H(c[0] == 0 and c[2] > 0)
        if kind == "oxS_s60_higher":
            c = site_counts(s, "ox_S_capable")
            return None if c is None else H(c[2] / c[3] > c[0] / c[1])
        if kind == "oxS_twice":
            c = site_counts(s, "ox_S_capable")
            return None if c is None else H(1.5 <= (c[2] / c[3]) / (c[0] / c[1]) <= 2.5)
        if kind == "sox_similar":
            c = site_counts(s, "sox_inmodel")
            return None if c is None else H(abs(c[0] / c[1] - c[2] / c[3]) < 0.1)
        r = scav(s)
        if r is None:
            return None
        def fr(site, cat=None, key="flux_triggered", cls=None):
            tot = {x["outkey"] for x in r if x["site"] == site and (cls is None or x["class"] == cls)}
            hit = {x["outkey"] for x in r if x["site"] == site and (cls is None or x["class"] == cls) and x[key] == "1"
                   and (x["category"] == cat if cat else x["category"] not in ("sulfoacetaldehyde", "sulfoacetate"))}
            return len(hit) / len(tot)
        if kind == "organoS_equal":
            return H(abs(fr("S59") - fr("S60")) < 0.05)
        if kind == "cysteate_s59_higher_within_class":
            return H(all(fr("S59", "cysteate", cls=c) > fr("S60", "cysteate", cls=c) for c in ("Bacilli", "Gammaproteobacteria"))
                     and fr("S59", "cysteate") > fr("S60", "cysteate"))
        if kind == "sq_dmsp_dead_end":
            return H(fr("S59", "sulfoquinovose") == 0 and fr("S60", "sulfoquinovose") == 0 and fr("S59", "DMSP") == 0
                     and fr("S60", "DMSP") == 0 and fr("S60", "sulfoquinovose", "gene_supported_present") > 0)
    return f


# ---------------------------------------------------------------- quantity table
M, R, S1, S2, D = ("sections/02_methods.tex", "sections/03_results.tex", "sections/supplement.tex",
                   "sections/13_supplement_flux.tex", "sections/04_discussion.tex")
Q = [
    # id, quantity, location, manuscript value, function, tolerance
    ("V1", "gapsmith version", f"{M}:53; {S1}:4", "0.1.0", q_version("gapsmith"), None),
    ("V2", "DIAMOND version", f"{S1}:4", "2.1.24", q_version("DIAMOND"), None),
    ("V3", "cobrapy version / LP solver", f"{M}:53; {S1}:6", "0.31.1 / GLPK", q_version("cobrapy (FBA)"), None),
    ("V4", "SMETANA version", f"{M}:53", "1.2.1", q_version("SMETANA"), None),
    ("V5", "Foldseek version", f"{S1}:21", "10.941cd33", q_version("Foldseek"), None),
    ("V6", "MMseqs2 version", f"{S1}:19", "13.4", q_version("MMseqs2"), None),
    ("M1", "genomes with a genome-scale model", f"{M}:53; {S1}:4; {S2}:3", "210 (130 S59, 80 S60)", q_nmodels, None),
    ("M2", "rebuilt models (same gapsmith binary, database, command)", f"{M}:53", "210 of 210", q_rebuild("built"), None),
    ("M3", "rebuilt models identical to shipped models", f"{M}:53", "(not stated)", q_rebuild("identical"), None),
    ("M4", "MR59-10 has no model (cause stated: manifest prefix collision with MR59-100)", f"{M}:38; {S1}:4",
     "no model", q_rebuild("mr59_10"), None),
    ("F1", "CBB-competent models S59 vs S60", f"{R}:217; {S1}:8; {S2}:5; {D}:11", "0/130 vs 6/80", q_dem_pair("cbb_competent"), None),
    ("F2", "CBB-competent genomes", f"{R}:217; {S1}:8",
     "14_MR60-28;41_MR60-2;FLYE-CONCOCT-60-BF1_28;METAMDBG-CONCOCT-60-WR1_4;METAMDBG-MaxBin2-60-BF1.006;METAMDBG-MetaBAT2-60-MD1.9",
     q_dem_list("cbb_competent"), None),
    ("F3", "RuBisCO prevalence Table 4 (CBB flux) S59 / S60", f"{R}:187", "0.000 / 0.075", q_dem_prev("cbb_competent", 130), None),
    ("F4", "genomes retaining RuBisCO in the model", f"{S2}:5", "7", q_dem_total("rubisco_inmodel"), None),
    ("F5", "genomes with carboxylase (EC 4.1.1.39) homology hit", f"{S2}:5; {S1}:8", "80", q_homol("rubisco_anyhit"), None),
    ("F6", "alternative autotrophic pathways: isolated markers only (rTCA, 3HP)", f"{S2}:5", "markers: 3HP,4HB,rTCA",
     q_altfix, None),
    ("F7", "flux-capable nitrogenase S59 vs S60", f"{S1}:8; {S2}:7; {R}:186", "0/130 vs 3/80", q_dem_pair("nif_flux_capable"), None),
    ("F8", "flux-capable nitrogenase genomes", f"{R}:226; {S1}:8",
     "FLYE-CONCOCT-60-BF1_37_sub;FLYE-MaxBin2-60-BF1.002;METAMDBG-MetaBAT2-60-MD1.18", q_dem_list("nif_flux_capable"), None),
    ("F9", "genomes with nitrogenase (EC 1.18.6.1) homology hit", f"{S2}:7; {S1}:8", "134", q_homol("nitrogenase_anyhit"), None),
    ("F10", "hydrogenase flux coupled to nitrogenase", f"{S2}:7; {S1}:8; {R}:226", "FLYE-CONCOCT-60-BF1_37_sub;FLYE-MaxBin2-60-BF1.002",
     q_dem_list("hyd_coupled"), None),
    ("F11", "[NiFe]-hydrogenase in model, Table 4 prevalence S59 (n=131) / S60", f"{R}:188", "0.153 / 0.362",
     q_dem_prev("hyd_inmodel", 131), None),
    ("F12", "oxidative sulfur flux S59 vs S60", f"{R}:213; {S1}:8; {S2}:9", "15/130 vs 19/80", q_dem_pair("ox_S_capable"), None),
    ("F13", "thiosulfate-oxidation (sox_inmodel) hits S59 / S60", f"{R}:213; {R}:185", "46.2% / 41.2%", q_dem_pct("sox_inmodel"), None),
    ("F14", "S60 PF02788 genomes also carrying Sox reactions in the model", f"{R}:226", "7/11", q_pf_sox, None),
    ("F15", "organosulfur catabolism (flux, viable) S59 vs S60", f"{R}:211; {S1}:6; sections/12_supplement_scavenging.tex:7",
     "108/130 (83.1%) vs 67/80 (83.8%)", q_scav_any, None),
    ("F16", "cysteate degradation (flux) S59 vs S60", f"{R}:211; {S1}:6; {R}:182",
     "38/130 (29.2%) vs 6/80 (7.5%)", q_scav_cat("cysteate", "flux_triggered"), None),
    ("F17", "cysteate within Bacilli S59 vs S60", f"{S1}:6; sections/12_supplement_scavenging.tex:7", "34% vs 11%", q_cyst_class("Bacilli"), None),
    ("F18", "cysteate within Gammaproteobacteria S59 vs S60", f"{S1}:6", "32% vs 6%", q_cyst_class("Gammaproteobacteria"), None),
    ("F19", "sulfoquinovose degradation by gene content S59 vs S60", f"{S1}:6", "26% vs 40%", q_scav_pct("sulfoquinovose", "gene_supported_present"), None),
    ("F20", "sulfoquinovose degradation feasible flux", f"{S1}:6; {R}:211", "0 vs 0", q_scav_n("sulfoquinovose", "flux_triggered"), None),
    ("F21", "DMSP degradation by gene content S59 vs S60", f"{S1}:6", "10% vs 4%", q_scav_pct("DMSP", "gene_supported_present"), None),
    ("F22", "DMSP degradation feasible flux", f"{S1}:6; {R}:211", "0 vs 0", q_scav_n("DMSP", "flux_triggered"), None),
    ("Q1", "statement: CBB-capable models occur only at Site 60", f"{S2}:5; {R}:217; {D}:11", "holds", q_qual("cbb_s60_only"), None),
    ("Q2", "statement: flux-capable nitrogenase only at Site 60", f"{S2}:7", "holds", q_qual("nif_s60_only"), None),
    ("Q3", "statement: oxidative sulfur capacity more common at Site 60", f"{R}:213; {S2}:9", "holds", q_qual("oxS_s60_higher"), None),
    ("Q4", "statement: oxidative sulfur capacity about twice as common at Site 60 (ratio 1.5-2.5)", f"{S2}:9", "holds", q_qual("oxS_twice"), None),
    ("Q5", "statement: permissive thiosulfate-oxidation hits at similar frequency (difference <10 points)", f"{R}:213", "holds", q_qual("sox_similar"), None),
    ("Q6", "statement: organosulfur catabolism equally common at both sites (difference <5 points)", f"{R}:211; sections/12_supplement_scavenging.tex:7", "holds", q_qual("organoS_equal"), None),
    ("Q7", "statement: cysteate degradation more prevalent at Site 59, also within Bacilli and Gammaproteobacteria", f"{R}:211; {S1}:6", "holds", q_qual("cysteate_s59_higher_within_class"), None),
    ("Q8", "statement: sulfoquinovose and DMSP pathways present by gene content carry zero flux", f"{R}:211; {S1}:6", "holds", q_qual("sq_dmsp_dead_end"), None),
    ("X1", "MRO Site 59 salt-crust soil", f"{S1}:454 (Table S13)", "0.786 (scored 12 of 12)", q_mro("S59__saltcrust_soil", "global"), 0.0005),
    ("X2", "MRO Site 59 sediment", f"{S1}:455", "0.752 (scored 60 of 61)", q_mro("S59__sediment", "v2"), 0.0005),
    ("X3", "MRO Site 59 shoreline soil", f"{S1}:456", "0.861 (scored 26 of 30)", q_mro("S59__soil", "v2"), 0.0005),
    ("X4", "MRO Site 59 surface water", f"{S1}:457", "0.764 (scored 27 of 27)", q_mro("S59__surfacewater", "global"), 0.0005),
    ("X5", "MRO Site 60 biofilm", f"{S1}:458", "0.773 (scored 41 of 45)", q_mro("S60__biofilm", "v2"), 0.0005),
    ("X6", "MRO Site 60 sediment", f"{S1}:459", "0.763 (scored 25 of 25)", q_mro("S60__sediment", "global"), 0.0005),
    ("X7", "MRO Site 60 surface water", f"{S1}:460", "0.777 (scored 9 of 9)", q_mro("S60__surfacewater", "global"), 0.0005),
    ("X8", "MRO range across seven communities", f"{R}:239", "0.752-0.861", q_mro_range, 0.0005),
    ("X9", "ten-genome focal community composition (Results)", f"{R}:239", "Allorhizobium 7,Hydrogenophaga 2,Rubrivivax 1",
     q_focal_genera, None),
    ("X9b", "ten-genome focal community composition (Methods)", f"{M}:53", "Allorhizobium,Hydrogenophaga,Rhodobacter,Roseovarius,Rubrivivax",
     q_focal_genera_set, None),
    ("X10", "MR60-2/MR60-28 donations claimed in Results (SMETANA>=0.10)", f"{R}:239",
     "all claimed donations present", q_claimed_pairs, None),
    ("X10b", "all MR60-2/MR60-28 donations (SMETANA>=0.10) in the focal community", "Table S13 Part B", "(not stated)", q_donors, None),
    ("X11", "heme / L-cysteine donations in the focal community (EQ60_MAG40 -> EQ60_MAG28)", f"{R}:239", "cpd00028:METAMDBG-MaxBin2-60-BF1.006->FLYE-MaxBin2-60-BF1.002;cpd00084:METAMDBG-MaxBin2-60-BF1.006->FLYE-MaxBin2-60-BF1.002", q_heme_cys_donors, None),
    ("X12", "directed interactions with SMETANA>=0.10, three focal communities", "Table S13 Part B / Fig. 9d", "(not stated)",
     q_detailed_rows, None),
    ("D1", "recurring unannotated families (>=3 genomes) linked to model gaps: recurring", f"{S1}:17", "57", q_dm("recurring"), None),
    ("D2", "families within 10 genes of a model pathway gap", f"{S1}:17", "15", q_dm("linked"), None),
    ("D3", "of these, sulfur-linked families", f"{S1}:17", "11", q_dm("sulfur"), None),
    ("D4", "top-ranked family", f"{S1}:17", "NPF0086 12 genomes S59 12", q_dm("top"), None),
    ("S1", "isolate unannotated representatives", f"{S1}:15; Table S14", "60415", q_struct_qc("iso", "any_unmapped", "records"), None),
    ("S2", "isolate unannotated median length (aa)", f"{S1}:15; Table S14", "218", q_struct_qc("iso", "any_unmapped", "median_length"), None),
    ("S3", "isolate unannotated <100 aa", "Table S14; Table S6", "13350", q_struct_qc("iso", "any_unmapped", "below_100_aa"), None),
    ("S4", "isolate structure-only representatives", f"{S1}:15; Table S14", "42890", q_struct_qc("iso", "stru_only_mapped", "records"), None),
    ("S5", "isolate structure-only median length (aa)", f"{S1}:15; Table S14", "275", q_struct_qc("iso", "stru_only_mapped", "median_length"), None),
    ("S6", "isolate structure-only <100 aa", "Table S14", "2966", q_struct_qc("iso", "stru_only_mapped", "below_100_aa"), None),
    ("S7", "MAG unannotated representatives", f"{S1}:15; Table S14", "161602", q_struct_qc("mag", "any_unmapped", "records"), None),
    ("S8", "MAG unannotated median length (aa)", f"{S1}:15; Table S14", "237", q_struct_qc("mag", "any_unmapped", "median_length"), None),
    ("S9", "MAG unannotated <100 aa", "Table S14", "23215", q_struct_qc("mag", "any_unmapped", "below_100_aa"), None),
    ("S10", "MAG structure-only representatives", "Table S14", "306", q_struct_qc("mag", "stru_only_mapped", "records"), None),
    ("S11", "MAG structure-only median length (aa)", "Table S14", "199", q_struct_qc("mag", "stru_only_mapped", "median_length"), None),
    ("S12", "isolate queries with AFDB50 match", f"{S1}:15; sections/14_supplement_reproducibility.tex:50", "157024",
     q_struct_map("iso", "distinct_listed_queries"), None),
    ("S13", "AFDB50 target structures (isolates)", f"{S1}:15", "105064", q_struct_map("iso", "unique_targets"), None),
    ("S14", "MAG Foldseek target rows", f"{S1}:21", "337", q_struct_map("mag", "target_rows"), None),
    ("S15", "isolate unannotated median length excluding stop '*'", "Table S14", "218", q_struct_len_excl_stop("iso_any_unmapped", "median_excl_stop"), None),
    ("S16", "isolate unannotated <100 aa excluding stop '*'", "Table S14", "13350", q_struct_len_excl_stop("iso_any_unmapped", "below100_excl"), None),
    ("S17", "isolate structure-only median excluding stop '*'", "Table S14", "275", q_struct_len_excl_stop("iso_stru_only_mapped", "median_excl_stop"), None),
    ("S18", "isolate structure-only <100 aa excluding stop '*'", "Table S14", "2966", q_struct_len_excl_stop("iso_stru_only_mapped", "below100_excl"), None),
    ("S19", "MAG unannotated median excluding stop '*'", "Table S14", "237", q_struct_len_excl_stop("mag_any_unmapped", "median_excl_stop"), None),
    ("S20", "MAG unannotated <100 aa excluding stop '*'", "Table S14", "23215", q_struct_len_excl_stop("mag_any_unmapped", "below100_excl"), None),
    ("S21", "isolate representatives (MMseqs2 90%/80%, catalogue proteomes)", f"{S1}:12; {S1}:19", "243591", q_cluster("WGS"), None),
    ("S22", "MAG representatives (MMseqs2 90%/80%, catalogue proteomes)", f"{S1}:12; {S1}:19", "255763", q_cluster("MAG"), None),
    ("S23", "genome set of the isolate structural archive", f"{S1}:12 (124 isolate assemblies)", "124 catalogue isolates", q_prefix("iso"), None),
    ("S24", "genome set of the MAG structural archive", f"{S1}:12 (87 MAGs)", "87 catalogue MAGs", q_prefix("mag"), None),
    ("S33", "iso stru_only_mapped mean length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "297.6", q_struct_qc("iso", "stru_only_mapped", "mean_length"), None),
    ("S34", "iso stru_only_mapped min length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "16", q_struct_qc("iso", "stru_only_mapped", "min_length"), None),
    ("S35", "iso stru_only_mapped max length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "3695", q_struct_qc("iso", "stru_only_mapped", "max_length"), None),
    ("S36", "iso any_unmapped mean length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "260.4", q_struct_qc("iso", "any_unmapped", "mean_length"), None),
    ("S37", "iso any_unmapped min length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "31", q_struct_qc("iso", "any_unmapped", "min_length"), None),
    ("S38", "iso any_unmapped max length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "5609", q_struct_qc("iso", "any_unmapped", "max_length"), None),
    ("S39", "mag stru_only_mapped mean length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "223.9", q_struct_qc("mag", "stru_only_mapped", "mean_length"), None),
    ("S40", "mag stru_only_mapped min length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "53", q_struct_qc("mag", "stru_only_mapped", "min_length"), None),
    ("S41", "mag stru_only_mapped max length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "870", q_struct_qc("mag", "stru_only_mapped", "max_length"), None),
    ("S42", "mag any_unmapped mean length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "276.5", q_struct_qc("mag", "any_unmapped", "mean_length"), None),
    ("S43", "mag any_unmapped min length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "20", q_struct_qc("mag", "any_unmapped", "min_length"), None),
    ("S44", "mag any_unmapped max length (workbook Table S14 Part A)", "Supplementary_Tables_S1_to_S15.xlsx Table S14", "9169", q_struct_qc("mag", "any_unmapped", "max_length"), None),
    ("S25", "re-run: isolate structure-only sample with AFDB50 hit passing filter", f"{S1}:15", "250/250", q_struct_rerun("iso_stru_only", "B_hit"), None),
    ("S26", "re-run: isolate structure-only sample, same top-1 target", f"{S1}:21", "250/250", q_struct_rerun("iso_stru_only", "same_target_B"), None),
    ("S27", "re-run: isolate both-modality sample with AFDB50 hit passing filter", f"{S1}:15", "250/250", q_struct_rerun("iso_both", "B_hit"), None),
    ("S28", "re-run: isolate both-modality sample, same top-1 target", f"{S1}:21", "250/250", q_struct_rerun("iso_both", "same_target_B"), None),
    ("S29", "re-run: isolate unannotated sample without passing AFDB50 hit", f"{S1}:15", "250/250", q_struct_rerun("iso_unmapped", "status_agree_B"), None),
    ("S30", "re-run: MAG structure-only (all 306) with AFDB50 hit passing filter", "Table S14", "306/306", q_struct_rerun("mag_stru_only", "B_hit"), None),
    ("S31", "re-run: MAG structure-only (all 306), same top-1 target", "Table S14", "306/306", q_struct_rerun("mag_stru_only", "same_target_B"), None),
    ("S32", "re-run: MAG unannotated sample without passing AFDB50 hit", "Table S14", "200/200", q_struct_rerun("mag_unmapped", "status_agree_B"), None),
]


def norm(v):
    return " ".join(str(v).split()).lower()


def num(v):
    try:
        return float(str(v).split()[0].split("/")[0].rstrip("%"))
    except ValueError:
        return None


def status(ms, v, tol):
    if v is None:
        return "not re-run"
    if norm(ms) == norm(v):
        return "reproduced"
    if tol is not None and num(ms) is not None and num(v) is not None and abs(num(ms) - num(v)) <= tol and \
            norm(ms.split(" ", 1)[1:]) == norm(v.split(" ", 1)[1:]):
        return f"reproduced within tolerance (abs {tol})"
    return "differs"


def build():
    out = []
    for qid, qn, loc, ms, fn, tol in Q:
        o = fn("orig")
        a = fn("shipped")
        b = fn("rebuilt")
        c = fn("pkg")
        out.append({"id": qid, "quantity": qn, "manuscript_location": loc, "manuscript_value": ms,
                    "original_output_value": "" if o is None else o,
                    "reproduced_value": "" if a is None else a, "status": status(ms, a, tol),
                    "reproduced_value_rebuilt_models": "" if b is None else b,
                    "status_rebuilt_models": status(ms, b, tol),
                    "reproduced_value_rebuilt_pkgseq_db": "" if c is None else c,
                    "status_rebuilt_pkgseq_db": status(ms, c, tol), "note": ""})
    return out


def main():
    rows = build()
    exp = {}
    for r in tsv(os.path.join(HERE, "expected_differences.tsv")) or []:
        exp[(r["id"], r["column"])] = r
    bad = []
    for r in rows:
        for col in ("status", "status_rebuilt_models", "status_rebuilt_pkgseq_db"):
            e = exp.get((r["id"], col))
            if e:
                r["note"] = (r["note"] + " " if r["note"] else "") + f"[{col}] {e['cause']}"
                if not r[col].startswith(e["expected_status"]):
                    bad.append(f"{r['id']} {col}: expected {e['expected_status']}, got {r[col]}")
            elif r[col] == "differs":
                bad.append(f"{r['id']} {col}: unexpected difference ({r['manuscript_value']} vs "
                           f"{r['reproduced_value'] if col == 'status' else r['reproduced_value_rebuilt_models'] if col == 'status_rebuilt_models' else r['reproduced_value_rebuilt_pkgseq_db']})")
    cols = list(rows[0])
    target = os.path.join(HERE, "comparison.tsv")
    if "--write" in sys.argv:
        with open(target, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    else:
        old = tsv(target)
        if old != [{k: v for k, v in r.items()} for r in rows]:
            bad.append("comparison.tsv differs from the recomputed table (run with --write after review)")
    c = defaultdict(int)
    for r in rows:
        c["shipped:" + r["status"].split(" (")[0]] += 1
        c["rebuilt:" + r["status_rebuilt_models"].split(" (")[0]] += 1
        c["rebuilt_pkgseq:" + r["status_rebuilt_pkgseq_db"].split(" (")[0]] += 1
    print(json.dumps(dict(sorted(c.items())), indent=1))
    for b in bad:
        print("UNEXPECTED:", b)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
