#!/usr/bin/env python3
"""Write ../quantities.tsv: the manuscript quantities in part-B scope, their manuscript and
original-output values (transcribed from the manuscript and from the shipped analysis outputs named in
each row) and the selector that check_reproduction.py uses to read the reproduced value from results/.

Manuscript locations refer to the manuscript sources (sections/*.tex) as shipped in this package.
"""
import csv
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / "quantities.tsv"
RS = "results/regression/shipped_tree"
FT = f"{RS}/fit_traits/diagnostic-tests.tsv"
PS = f"{RS}/phylo_stats/stats_results.tsv"
SEEDS = "results/regression/seeds_shipped_tree/seed_ranges.tsv"
PRIM = f"{RS}/phylo_stats/trait_table.tsv"
DIAGT = f"{RS}/fit_traits/trait_table.tsv"
rows = []
def q(id, quantity, loc, man, orig, sel, cmp, note=""):
    rows.append(dict(id=id, quantity=quantity, location=loc, manuscript_value=man, original_value=orig,
                     selector=sel, compare=cmp, note=note))

# ---------------------------------------------------------------- phylogeny
q("phy-model", "tree inference model (FastTree 2)", "sections/02_methods.tex:38", "WAG+CAT", "LG+CAT20 with Gamma20 rescaling (-lg -gamma; original fasttree.log on IBEX)",
  "json:results/phylogeny/phylogeny_summary.json:original_model", "str", "the original FastTree log records LG, not WAG")
q("phy-markers", "bac120 marker alignment retained for all genomes", "sections/02_methods.tex:38", "211",
  "211 (gtdbtk.bac120.user_msa)", "json:results/phylogeny/phylogeny_summary.json:msa_sequences", "round")
q("phy-msa-identical", "rebuilt GTDB-Tk 2.5.2 bac120 MSA identical to the shipped MSA", "sections/02_methods.tex:38", "yes", "",
  "json:results/phylogeny/phylogeny_summary.json:msa_identical_to_shipped", "str")
for t in ("rebuilt_lg_gamma", "rebuilt_wag_cat"):
    q(f"phy-rf-{t}", f"normalized Robinson-Foulds distance, shipped tree vs {t}", "Fig. 3a; sections/02_methods.tex:38", "0", "",
      f"tsv:results/phylogeny/tree_comparison.tsv:tree={t}:normalized_RF", "abs:0.05",
      "manuscript implies one tree; 0 = identical topology. Tolerance 0.05 = up to 5% of bipartitions differ")
    q(f"phy-clades-{t}", f"clade memberships (classes, named genera, SGCs, SC_134 replicon trio) monophyletic in shipped tree but not in {t}",
      "Fig. 3a, Fig. 6, sections/03_results.tex:165", "0", "", f"json:results/phylogeny/phylogeny_summary.json:monophyly_lost.{t}", "round")

# ---------------------------------------------------------------- Table 4 / S12
T4 = {  # trait: (line, S59 prev, S60 prev, ordinary P, class P, coef, phylo P, D, P_B)
 "umuC_tls": (179, "0.244", "0.000", "sep.", "sep.", "-3.220", "0.184", "-0.255", "0.945"),
 "ectoine": (180, "0.473", "0.225", "4.1e-4", "9.1e-6", "-0.001", "0.995", "-0.029", "0.621"),
 "kdp_potassium": (181, "0.053", "0.400", "4.3e-8", "6.2e-8", "0.187", "0.550", "0.132", "0.175"),
 "cysteate": (182, "0.290", "0.075", "5.2e-4", "7.5e-3", "0.000", "1.000", "0.191", "0.076"),
 "taurine_dox": (183, "0.031", "0.037", "0.784", "0.768", "0.000", "1.000", "-0.038", "0.561"),
 "dsrAB": (184, "0.000", "0.013", "n.t.", "n.t.", "n.t.", "n.t.", "n.t.", "n.t."),
 "sox_thiosulf": (185, "0.462", "0.412", "0.451", "0.055", "-0.063", "0.784", "0.141", "0.103"),
 "nif_nitrogenase": (186, "0.000", "0.037", "sep.", "sep.", "-0.001", "0.998", "-1.558", "0.993"),
 "rubisco_cbb": (187, "0.000", "0.075", "sep.", "sep.", "n.t.", "n.t.", "-0.571", "0.913"),
 "hyd_nife": (188, "0.153", "0.362", "6.3e-4", "0.577", "0.165", "0.513", "0.260", "0.027"),
 "t4ss_conj": (189, "0.023", "0.175", "7.6e-4", "0.160", "1.398", "0.0131", "0.501", "0.004"),
 "nir_denit": (190, "0.260", "0.200", "0.325", "0.152", "0.114", "0.695", "0.280", "0.014"),
}
ORIG = {}  # original outputs: analyses-ibex/12_phylo_trait/stats_results.tsv and review-loop diagnostic-tests.tsv
for r in csv.DictReader(open(Path(__file__).resolve().parents[3] / "analyses-ibex/12_phylo_trait/stats_results.tsv"), delimiter="\t"):
    ORIG[r["trait"]] = r
DIAG = {}
for r in csv.DictReader(open(Path(__file__).resolve().parents[3] / "provenance/review-loop/05-revision-round2/reproduction/diagnostic-tests.tsv", newline=""), delimiter="\t"):
    DIAG[r["trait"]] = r
MODEL = {"cysteate", "sox_thiosulf", "nif_nitrogenase", "rubisco_cbb", "hyd_nife"}
for t, (ln, p59, p60, op, cp, coef, pp, D, PB) in T4.items():
    L = f"sections/03_results.tex:{ln} (Table 4)"
    o = ORIG[t]
    for site, man, col in (("S59", p59, "S59_prev"), ("S60", p60, "S60_prev")):
        note = ""
        if t in MODEL and site == "S59":
            note = "caption says model-derived prevalences use n=130 at Site 59 (complete case); value computed on the n=211 primary table and on the n=210 table in the next row"
        q(f"T4-{t}-prev{site}", f"{t} prevalence {site} (primary trait table, n=211)", L, man, o[col], f"prev:{PRIM}:{t}:{site}", "round", note)
        if t in MODEL and site == "S59":
            q(f"T4-{t}-prev{site}-cc", f"{t} prevalence {site} (complete-case trait table, n=210)", L, man, "", f"prev:{DIAGT}:{t}:{site}", "round")
    if t == "dsrAB":
        q(f"T4-{t}-npos", "dsrAB positive genomes (untestable)", L, "1", o["n_pos"], f"tsv:{PS}:trait={t}:n_pos", "round")
        continue
    if op == "sep.":
        q(f"T4-{t}-ordP", f"{t} ordinary glm: complete separation (absent at one site)", L, "sep.", f"glm P {o['glm_p']} (separation)",
          f"prev:{PRIM}:{t}:{'S60' if p60 == '0.000' else 'S59'}", "zero")
    else:
        q(f"T4-{t}-ordP", f"{t} ordinary glm P (site)", L, op, o["glm_p"], f"tsv:{PS}:trait={t}:glm_p", "sig" if "e" in op else "round")
    if cp == "sep.":
        pass
    else:
        q(f"T4-{t}-classP", f"{t} class-adjusted glm P (site), fit_traits.R", L, cp, DIAG[t]["class_p"], f"tsv:{FT}:trait={t}:class_p", "sig" if "e" in cp else "round")
    if coef != "n.t.":
        q(f"T4-{t}-coef", f"{t} phyloglm site coefficient (primary run)", L, coef, o["phyloglm_coef"], f"range:{SEEDS}:{t}:phyloglm_coef", "inrange",
          "primary run (phylo_stats2.R) sets no seed; multi2di resolves polytomies at random")
        q(f"T4-{t}-phyP", f"{t} phyloglm P (primary run)", L, pp, o["phyloglm_p"], f"range:{SEEDS}:{t}:phyloglm_p", "inrange",
          "primary run sets no seed; range over 50 seeds")
    else:
        q(f"T4-{t}-phyP", f"{t} phyloglm not testable (boundary under separation)", L, "n.t.", "phyloglm error (primary run)",
          f"range:{SEEDS}:{t}:phyloglm_p", "str", "seed-dependent: the fit fails (n.t.) in most seeds and returns P~1 in the rest (n_runs column of seed_ranges.tsv); seed 20261012 returns P=1")
    q(f"T4-{t}-D", f"{t} Fritz-Purvis D", L, D, o["D"], f"range:{SEEDS}:{t}:D", "inrange", "1,000 permutations, no seed in the original; range over 50 seeds")
    q(f"T4-{t}-PB", f"{t} D P_Brownian", L, PB, o["D_p_brownian"], f"range:{SEEDS}:{t}:D_p_brownian", "inrange", "range over 50 seeds")
    q(f"T4-{t}-Prand", f"{t} D P_random < 0.001", "sections/03_results.tex:165, 170 (Table 4 caption)", "<0.001", o["D_p_random"],
      f"tsv:{PS}:trait={t}:D_p_random", "lt:0.001", "seed 20261012 run; over 50 seeds the maximum is in seed_ranges.tsv")
# Table S12 complete-case columns (fit_traits.R)
S12 = {"t4ss_conj": ("1.398", "0.0131", "0.144"), "umuC_tls": ("-3.220", "0.1837", "1.000"), "hyd_nife": ("0.165", "0.5152", "1.000"),
       "kdp_potassium": ("0.192", "0.5439", "1.000"), "nir_denit": ("0.114", "0.6949", "1.000"), "sox_thiosulf": ("-0.062", "0.7889", "1.000"),
       "ectoine": ("-0.001", "0.9947", "1.000"), "nif_nitrogenase": ("0.000", "0.9999", "1.000"), "cysteate": ("0.000", "0.9991", "1.000"),
       "taurine_dox": ("0.000", "0.9995", "1.000"), "rubisco_cbb": ("0.000", "0.9995", "1.000")}
for t, (c, p, qq) in S12.items():
    L = "sections/supplement.tex:426-436 (Table S12, complete-case columns)"
    d = DIAG[t]
    q(f"S12-{t}-coef", f"{t} phyloglm coefficient, complete-case seeded run", L, c, f"{float(d['coef']):.3f}", f"tsv:{FT}:trait={t}:coef", "round")
    q(f"S12-{t}-p", f"{t} phyloglm P, complete-case seeded run", L, p, f"{float(d['p']):.4f}", f"tsv:{FT}:trait={t}:p", "round",
      "boundary fit (estimate ~0)" if t in ("nif_nitrogenase", "rubisco_cbb") else "")
    q(f"S12-{t}-q", f"{t} BH q across the 11 finite fits", L, qq, f"{float(d['q_finite']):.3f}", f"tsv:{FT}:trait={t}:q_finite", "round")
q("S12-t4ss-q10", "t4ss_conj BH q across the 10 converged fits", "sections/03_results.tex:165; sections/supplement.tex:439", "0.131", "0.131",
  f"bh:{PS}:phyloglm_p:t4ss_conj:10", "round", "family of 10 finite tests as in the original (RuBisCO fit fails in the original run); with seed 20261012 the RuBisCO fit is finite and the 11-test q is 0.144")
q("S12-t4ss-q12", "t4ss_conj BH q across 12 planned tests", "sections/supplement.tex:439", "0.157", f"{float(DIAG['t4ss_conj']['q_planned']):.3f}",
  f"tsv:{FT}:trait=t4ss_conj:q_planned", "round")
q("S12-sox-npos-cc", "sox_thiosulf positives with MR59-10 masked", "sections/supplement.tex:438", "93", DIAG["sox_thiosulf"]["n_positive"],
  f"tsv:{FT}:trait=sox_thiosulf:n_positive", "round")
q("txt-finite-tests", "converged finite phylogenetic tests (primary run; seed 20261012)", "sections/02_methods.tex:46", "10", "10",
  f"json:results/regression/regression_summary.json:shipped_tree.n_finite_primary", "round")
q("txt-D-min", "lowest D across testable traits", "sections/03_results.tex:165", "-1.558", "-1.558", f"range:{SEEDS}:nif_nitrogenase:D", "inrange")
q("txt-D-max", "highest D across testable traits", "sections/03_results.tex:165; Fig. 6b caption (:161)", "0.501", "0.501", f"range:{SEEDS}:t4ss_conj:D", "inrange")
q("txt-four-lose", "ectoine, Kdp, cysteate, [NiFe]-hydrogenase: phyloglm P > 0.05 (site effect lost)", "sections/00_abstract.tex:2; sections/03_results.tex:165; sections/04_discussion.tex:7",
  "yes", "yes (P 0.513-1.000)", "json:results/regression/regression_summary.json:shipped_tree.four_lose_site_effect", "str")
q("txt-four-ordP-range", "ordinary P of those four traits, maximum", "sections/03_results.tex:165", "6.3e-4", "6.32e-4", f"tsv:{PS}:trait=hyd_nife:glm_p", "sig")
q("txt-four-ordP-min", "ordinary P of those four traits, minimum", "sections/03_results.tex:165", "4.3e-8", "4.26e-8", f"tsv:{PS}:trait=kdp_potassium:glm_p", "sig")
q("txt-four-phyP-min", "phyloglm P of those four traits, minimum", "sections/03_results.tex:165", "0.51", "0.513", f"tsv:{PS}:trait=hyd_nife:phyloglm_p", "round")
q("txt-t4ss-only", "t4ss_conj is the only trait with phyloglm P < 0.05", "sections/03_results.tex:165", "yes", "yes",
  "json:results/regression/regression_summary.json:shipped_tree.only_t4ss_nominal", "str")
# exact re-execution of fit_traits.R on IBEX (module R/4.5.0, ~/Rlibs), shipped inputs
IB = "results/regression/shipped_tree_ibex/diagnostic-tests.tsv"
for t, col in (("t4ss_conj", "coef"), ("t4ss_conj", "p"), ("kdp_potassium", "coef"), ("kdp_potassium", "p"), ("ectoine", "class_p")):
    q(f"R-ibex-{t}-{col}", f"fit_traits.R re-executed on IBEX, {t} {col}", "provenance/review-loop/05-revision-round2/reproduction/diagnostic-tests.tsv",
      DIAG[t][col], DIAG[t][col], f"tsv:{IB}:trait={t}:{col}", "abs:1e-6", "same R, package versions and seed as the shipped run (job 55478725)")
# rebuilt-tree variants
for v in ("rebuilt_lg_gamma", "rebuilt_wag_cat"):
    RV = f"results/regression/{v}"
    for t in ("umuC_tls", "ectoine", "kdp_potassium", "cysteate", "taurine_dox", "sox_thiosulf", "nif_nitrogenase", "hyd_nife", "t4ss_conj", "nir_denit"):
        ln, *_r = T4[t]
        q(f"RB-{v}-{t}-phyP", f"{t} phyloglm P on {v} tree (seed 20261012)", f"sections/03_results.tex:{ln} (Table 4)", T4[t][6], ORIG[t]["phyloglm_p"],
          f"tsv:{RV}/phylo_stats/stats_results.tsv:trait={t}:phyloglm_p", "abs:0.05", "tolerance 0.05 on P; what matters is the side of 0.05")
        q(f"RB-{v}-{t}-D", f"{t} D on {v} tree", f"sections/03_results.tex:{ln} (Table 4)", T4[t][7], ORIG[t]["D"],
          f"tsv:{RV}/phylo_stats/stats_results.tsv:trait={t}:D", "abs:0.12" if t == "nif_nitrogenase" else "abs:0.05", "single seed; permutation noise on the shipped tree is about +-0.03 (+-0.12 for nitrogenase, 3 positives)")
    q(f"RB-{v}-t4ss-coef", f"t4ss_conj phyloglm coefficient on {v} tree", "sections/03_results.tex:165", "1.398", "1.398",
      f"tsv:{RV}/phylo_stats/stats_results.tsv:trait=t4ss_conj:phyloglm_coef", "abs:0.1")
    q(f"RB-{v}-four-lose", f"four traits lose site effect on {v} tree", "sections/00_abstract.tex:2; sections/03_results.tex:165", "yes", "yes",
      f"json:results/regression/regression_summary.json:{v}.four_lose_site_effect", "str")
    q(f"RB-{v}-t4ss-only", f"t4ss_conj only nominal phyloglm P < 0.05 on {v} tree", "sections/03_results.tex:165", "yes", "yes",
      f"json:results/regression/regression_summary.json:{v}.only_t4ss_nominal", "str")
    q(f"RB-{v}-t4ss-q10", f"t4ss_conj BH q (10 finite) on {v} tree", "sections/03_results.tex:165", "0.131", "0.131",
      f"bh:{RV}/phylo_stats/stats_results.tsv:phyloglm_p:t4ss_conj:10", "abs:0.02", "family of 10 finite tests")
    q(f"RB-{v}-allclumped", f"all testable traits reject random dispersion (P_random < 0.001) on {v} tree", "sections/03_results.tex:165", "yes", "yes",
      f"json:results/regression/regression_summary.json:{v}.all_Prandom_lt_0_001", "str")
    q(f"RB-{v}-classP-t4ss", f"t4ss_conj complete-case phyloglm P (fit_traits.R) on {v} tree", "sections/supplement.tex:426", "0.0131", "0.0131",
      f"tsv:{RV}/fit_traits/diagnostic-tests.tsv:trait=t4ss_conj:p", "abs:0.01")
# agent A's re-run trait table (third variant), if present
A_DONE = (OUT.parent / "results/regression/A_traits_shipped_tree/phylo_stats/stats_results.tsv").exists()
for v in ("A_traits_shipped_tree", "A_traits_rebuilt_tree"):
    if not A_DONE:
        q(f"A-{v}", f"Table 4 regression on agent A's re-run trait table ({v})", "sections/03_results.tex:165-190", "", "", "none", "none",
          "not re-run: agent A's reproduced trait table was not in repro-20261111/shared/ when part B finished")
        continue
    q(f"A-{v}-four-lose", f"four traits lose site effect ({v})", "sections/03_results.tex:165", "yes", "",
      f"json:results/regression/regression_summary.json:{v}.four_lose_site_effect", "str", "agent A's reproduced trait table")
    q(f"A-{v}-t4ss-P", f"t4ss_conj phyloglm P ({v})", "sections/03_results.tex:165", "0.0131", "0.0131",
      f"tsv:results/regression/{v}/phylo_stats/stats_results.tsv:trait=t4ss_conj:phyloglm_p", "abs:0.01", "agent A's reproduced trait table")

# ---------------------------------------------------------------- lineage sharing
LS = "json:results/lineage/lineage_sharing.json"
q("lin-genera", "named genera in the catalog", "sections/03_results.tex:132", "84", "84", f"{LS}:named_genera", "round")
q("lin-onesite", "named genera restricted to one site", "sections/03_results.tex:132", "79", "79", f"{LS}:named_genera_one_site", "round")
q("lin-onesite-pct", "percentage of named genera restricted to one site", "sections/00_abstract.tex:2; sections/03_results.tex:132,165; sections/04_discussion.tex:7", "94.0", "94.0", f"{LS}:named_genera_one_site_pct", "round")
q("lin-five-genera", "Site 59 genera with >= 5 genomes", "sections/02_methods.tex:48", "5", "7 (Bacillus 14 and Metabacillus 6 also qualify)",
  f"{LS}:site59_genera_ge5_count", "round", "Methods says five; the pangenome set is the five halophilic Gammaproteobacteria genera (as Results :196 states)")
q("lin-sgc-both", "SGCs with genomes from both sites (not stated; supports lineage replacement)", "not stated", "", "", f"{LS}:sgc_both_sites", "info", "4 of 122 SGCs span both sites")

# ---------------------------------------------------------------- endemicity
EN = "json:results/endemicity/endemicity_summary.json"
for var, cmp, note in (("qi_n210", "round", "original procedure: skani --qi (each contig a separate query, best contig per genome), 210 genomes"),
                       ("fastani_n210", "round", "fastANI (the tool named in Methods) on the genome, 10 best skani candidates, 210 genomes")):
    tag = var.split("_")[0]
    q(f"end-{tag}-cosmo", f"genomes with ANI >= 95% and AF >= 30% ({tag})", "sections/03_results.tex:128; Fig. S5 (sections/supplement.tex:60)", "150", "150", f"{EN}:{var}.all.cosmopolitan", cmp, note)
    q(f"end-{tag}-regional", f"genomes with best ANI 80-95% ({tag})", "sections/03_results.tex:128", "51", "51", f"{EN}:{var}.all.regional", cmp, note)
    q(f"end-{tag}-unmatched", f"genomes without a hit >= 80% ANI ({tag})", "sections/03_results.tex:128", "9", "9", f"{EN}:{var}.all.unmatched", cmp, note)
    q(f"end-{tag}-nospecies", f"genomes lacking a species-level match ({tag})", "sections/03_results.tex:128", "60", "60", f"{EN}:{var}.all.no_species_match", cmp, note)
    q(f"end-{tag}-nospecies-pct", f"percentage lacking a species-level match ({tag})", "sections/03_results.tex:128", "28.6", "28.6", f"{EN}:{var}.all.no_species_match_pct", cmp, note)
    q(f"end-{tag}-S60", f"Site 60 genomes lacking a species match ({tag})", "sections/03_results.tex:128; sections/04_discussion.tex:5", "37", "37", f"{EN}:{var}.S60.no_species_match", cmp, note)
    q(f"end-{tag}-S60-pct", f"Site 60 percentage lacking a species match ({tag})", "sections/03_results.tex:128; sections/04_discussion.tex:5", "46.2", "46.2", f"{EN}:{var}.S60.no_species_match_pct", cmp, note)
    q(f"end-{tag}-S59", f"Site 59 genomes lacking a species match ({tag})", "sections/03_results.tex:128", "23", "23", f"{EN}:{var}.S59.no_species_match", cmp, note)
    q(f"end-{tag}-S59-pct", f"Site 59 percentage lacking a species match ({tag})", "sections/03_results.tex:128", "17.7", "17.7", f"{EN}:{var}.S59.no_species_match_pct", cmp, note)
q("end-tool", "ANI tool used for the GTDB R226 comparison", "sections/02_methods.tex:38; sections/03_results.tex:128", "fastANI", "skani 0.3.1 --qi (07_endemicity/RESULTS.md)",
  "json:results/endemicity/endemicity_tool.json:original_tool", "str")
q("end-n211-nospecies", "all 211 genomes lacking a species match, fastANI (MR59-10 included)", "sections/02_methods.tex:38", "", "", f"{EN}:fastani_n211.all.no_species_match", "info",
  "the MR59-10 omission was a crosswalk key collision, not a tool limitation; included here")

# ---------------------------------------------------------------- pangenome
PG = "results/pangenome/pangenome_target_genes.tsv"
for g, n in (("Salinivibrio", "12"), ("Idiomarina", "10"), ("Halomonas", "9"), ("Vreelandella", "8"), ("Marinobacter", "5")):
    q(f"pan-{g}-n", f"{g} genomes in pangenome", "sections/02_methods.tex:48; sections/03_results.tex:196", n, n,
      f"tsv:results/pangenome/pangenome_counts.tsv:genus={g}&run=panaroo:genomes", "round")
    for run in ("panaroo", "original_roary"):
        q(f"pan-{g}-core90-{run}", f"{g} core families (>= 90%), {run}", "sections/02_methods.tex:48 (definition; counts not stated)", "", "",
          f"tsv:results/pangenome/pangenome_counts.tsv:genus={g}&run={run}:core90", "info", "count not stated in the manuscript")
        q(f"pan-{g}-acc-{run}", f"{g} shell (15-90%) families, {run}", "sections/02_methods.tex:48 (counts not stated)", "", "",
          f"tsv:results/pangenome/pangenome_counts.tsv:genus={g}&run={run}:shell15_90", "info", "count not stated in the manuscript")
CLAIMS = [("Halomonas", g, "1.0") for g in ("umuC", "umuD", "dinB", "recA", "lexA", "ectA", "ectB", "ectC")] + \
         [("Vreelandella", g, "1.0") for g in ("umuC", "umuD", "dinB", "recA", "lexA", "ectA", "ectB", "ectC")] + \
         [("Salinivibrio", "umuC", "0.0"), ("Salinivibrio", "umuD", "0.0"), ("Salinivibrio", "imuA", "1.0"), ("Salinivibrio", "imuB", "1.0")] + \
         [(g, x, "1.0") for g in ("Idiomarina", "Marinobacter") for x in ("recA", "lexA", "dinB")] + \
         [(g, x, "0.0") for g in ("Idiomarina", "Marinobacter") for x in ("umuC", "imuB", "ectC")]
for g, gene, frac in CLAIMS:
    for run in ("panaroo", "original_roary"):
        q(f"pan-{g}-{gene}-{run}", f"{g}: fraction of genomes carrying {gene} ({run})", "sections/03_results.tex:196; sections/04_discussion.tex:7; Fig. 6c",
          frac, "", f"tsv:{PG}:genus={g}&run={run}&gene={gene}:fraction", "round",
          "0.0 rows encode 'lacked' / 'retained only recA, lexA and dinB'" if frac == "0.0" else "")
q("pan-tool", "pangenome tool", "sections/02_methods.tex:48", "Panaroo v1.5.2 --clean-mode strict", "Roary 3.13.0 -i 95 -cd 95 (05_strain_pangenome/03_roary.sbatch)",
  "json:results/pangenome/pangenome_tool.json:original_tool", "str")

# ---------------------------------------------------------------- replicons and mobile elements
GN = "json:results/genomad/genomad_summary.json"
RP = "json:results/replicon/replicon_summary.json"
q("gn-version", "geNomad version", "sections/02_methods.tex:50", "1.11.1", "1.12.0 (original logs)", "json:results/genomad/genomad_version.json:version", "str")
q("gn-rbcL-genomes", "genomes with a PF02788 RuBisCO large-chain gene", "sections/03_results.tex:217", "16", "16", f"{GN}:rbcL_genomes", "round")
q("gn-rbcL-copies", "PF02788 RuBisCO gene copies", "sections/03_results.tex:217; Fig. 9c", "18", "18", f"{GN}:rbcL_copies", "round")
q("gn-rbcL-S59", "Site 59 genomes with PF02788", "sections/03_results.tex:217", "5", "5", f"{GN}:rbcL_genomes_by_site.S59", "round")
q("gn-rbcL-S60", "Site 60 genomes with PF02788", "sections/03_results.tex:217", "11", "11", f"{GN}:rbcL_genomes_by_site.S60", "round")
q("gn-rbcL-S59-chrom", "Site 59 PF02788 copies chromosomal", "sections/03_results.tex:217", "5", "5", f"{GN}:rbcL_site59_classes.chromosome", "round")
q("gn-rbcL-plasmid", "plasmid-borne PF02788 copies", "sections/04_discussion.tex:9; sections/replicon-details.tex:2", "4", "4", f"{GN}:family_by_class.rbcL:plasmid", "round")
q("gn-rbcL-chrom", "chromosomal PF02788 copies", "Fig. 9c", "14", "14", f"{GN}:family_by_class.rbcL:chromosome", "round")
q("gn-sox-total", "soxABXYZ copies localized", "sections/replicon-details.tex:2", "93", "81 (target_gene_contig_class.tsv)", f"{GN}:sox_core_copies", "round")
q("gn-sox-chrom", "chromosomal soxABXYZ copies", "sections/replicon-details.tex:2", "92", "80", f"{GN}:sox_core_chromosomal", "round")
q("gn-nifD", "nifD copies chromosomal (all)", "sections/replicon-details.tex:2", "6", "6", f"{GN}:nifDK_by_class.nifD:chromosome", "round", "manuscript: every nifD copy chromosomal; count from original output")
q("gn-conj-total", "conjugation/T4SS (ConjScan) marker genes catalogue-wide", "sections/replicon-details.tex:2", "780", "760 (210 genomes, MR59-10 not run)", f"{GN}:conjscan_genes_total", "round")
q("gn-conj-plasmid", "ConjScan genes on plasmid contigs", "sections/replicon-details.tex:2", "209", "", f"{GN}:conjscan_genes_plasmid", "round")
q("gn-conj-chrom", "ConjScan genes on chromosomal contigs", "sections/replicon-details.tex:2", "571", "", f"{GN}:conjscan_genes_chromosome", "round")
for g, c, L, s in (("MR60-2", "contig_3", "233985", "0.9717"), ("MR60-28", "contig_1", "233987", "0.9705"), ("EQ60_MAG03", "ctg1401", "233984", "0.9705")):
    q(f"rep-len-{g}", f"{g} {c} length (bp)", "Fig. 9a caption (sections/03_results.tex:231); sections/replicon-details.tex:2", L, L, f"{RP}:contigs.{g}.length_bp", "round")
q("rep-score-min", "geNomad plasmid score, lowest of the three", "sections/replicon-details.tex:2", "0.970", "0.9705", "tsv:results/genomad/contig_classification.tsv:genome=MR60-28&contig=contig_1:plasmid_score", "abs:0.001", "0.9705 rounds to 0.971")
q("rep-score-max", "geNomad plasmid score, highest of the three", "sections/replicon-details.tex:2", "0.972", "0.9717", "tsv:results/genomad/contig_classification.tsv:genome=MR60-2&contig=contig_3:plasmid_score", "round")
q("rep-216", "open reading frames shared by the three replicons", "sections/replicon-details.tex:2", "216", "216 = geNomad n_genes of MR60-2 contig_3 and MR60-28 contig_1 (219 on ctg1401)",
  f"{RP}:rbh.rbh_MR60-2_MR60-28", "round", "reproduced value = reciprocal best hits between MR60-2 and MR60-28 package proteins; the manuscript number equals geNomad's gene count of one replicon, not a shared-ORF count")
q("rep-49", "KEGG orthologs shared by the three replicons (geNomad marker annotation)", "sections/03_results.tex:231; sections/replicon-details.tex:2", "49", "",
  "json:results/replicon/replicon_genomad_kos.json:shared_three", "round", "with KofamScan 1.0a on the package proteins the three replicons share 115 KOs (replicon_summary.json)")
q("rep-collinear", "MR60-28 replicon aligns collinearly to MR60-2 in two same-strand blocks (circular permutation)", "sections/03_results.tex:235", "2", "",
  f"{RP}:pairwise.MR60-28_vs_MR60-2.primary_blocks", "round")
q("rep-collinear-MAG", "EQ60_MAG03 replicon aligns collinearly to MR60-2 in two same-strand blocks", "sections/03_results.tex:235", "2", "",
  f"{RP}:pairwise.EQ60_MAG03_vs_MR60-2.primary_blocks", "round")
q("rep-cbbM-start", "cbbM start on MR60-2 contig_3 (kb)", "Fig. 9b caption (sections/03_results.tex:231)", "95.4", "",
  "json:results/replicon/replicon_regions.json:cbbM_start_kb", "round", "region 89.1-118.2 kb = -6.3 to +22.8 kb from the cbbM start, so cbbM starts at 95.4 kb")
q("rep-K01601", "cbbM KOfam K01601 E-value", "sections/replicon-details.tex:2", "1.3e-108", "", f"{RP}:kofam.K01601_evalue.MR60-2", "sig", "KofamScan 1.0a with the project KOfam profiles")
q("rep-noconj", "ConjScan conjugation genes on MR60-2 contig_3", "sections/03_results.tex:235; sections/04_discussion.tex:9", "0", "", "json:results/replicon/replicon_genomad_kos.json:conjscan_contig3", "round")
q("rep-depth-MR60-2-rep", "MR60-2 replicon read depth", "sections/replicon-details.tex:4", "138", "", f"{RP}:depth.MR60-2.replicon_meandepth", "abs:5", "minimap2 map-ont + samtools coverage, not the Flye estimate")
q("rep-depth-MR60-2-chr", "MR60-2 chromosome read depth", "sections/replicon-details.tex:4", "136", "", f"{RP}:depth.MR60-2.chromosome_meandepth", "abs:5", "")
q("rep-depth-MR60-28-rep", "MR60-28 replicon read depth", "sections/replicon-details.tex:4", "175", "", f"{RP}:depth.MR60-28.replicon_meandepth", "abs:5", "")
q("rep-depth-MR60-28-chr", "MR60-28 chromosome read depth", "sections/replicon-details.tex:4", "178", "", f"{RP}:depth.MR60-28.chromosome_meandepth", "abs:5", "")
q("rep-depth-MAG03-rep", "EQ60_MAG03 replicon depth (metaMDBG header coverage)", "sections/replicon-details.tex:4", "18.0", "17.98 (ctg1401 header)", "json:results/replicon/mag03_header_coverage.json:ctg1401", "round", "read from the package FASTA header, not recomputed; read mapping to the bin gives 23.1")
q("rep-depth-MAG03-chr", "EQ60_MAG03 chromosome depth (metaMDBG header coverage)", "sections/replicon-details.tex:4", "18.8", "18.76 (ctg1408 header)", "json:results/replicon/mag03_header_coverage.json:ctg1408", "round", "read mapping to the bin gives 27.9")
q("rep-junction", "reads spanning the end-to-start junction of MR60-2 contig_3 (circularity)", "sections/03_results.tex:235 (circularly permuted)", "", "", f"{RP}:depth.MR60-2.junction_spanning_reads", "info", "not stated; 97 reads (MR60-28: 224; MAG03: 12) span the junction")
q("rak-MR60-2-contig", "RAK-PR hifiasm contig length containing MR60-2 replicon", "sections/replicon-details.tex:4", "298539", "298539", f"{RP}:rakpr.MR60-2.target_contigs.0.1", "round")
q("rak-MR60-28-contig", "RAK-PR hifiasm contig length containing MR60-28 replicon", "sections/replicon-details.tex:4", "296630", "296630", f"{RP}:rakpr.MR60-28.target_contigs.0.1", "round")
q("rak-MR60-28-ident", "identical aligned bases, MR60-28 replicon vs hifiasm", "sections/replicon-details.tex:4", "233977", "233977", f"{RP}:rakpr.MR60-28.sum_matches", "round")
q("rak-MR60-2-a1", "MR60-2 alignment block 1 (bp)", "sections/replicon-details.tex:4", "191360", "191360", f"{RP}:rakpr.MR60-2.alignments.0.7", "round")
q("rak-MR60-2-a2", "MR60-2 alignment block 2 (bp)", "sections/replicon-details.tex:4", "107179", "107179", f"{RP}:rakpr.MR60-2.alignments.1.7", "round")
q("rep-MAG40-len", "EQ60_MAG40 ctg8311 length (kb)", "sections/replicon-details.tex:2", "20720", "20720", f"{RP}:contigs.EQ60_MAG40.length_bp", "round")
q("rep-MAG40-plasmid", "EQ60_MAG40 ctg8311 classified as plasmid", "sections/replicon-details.tex:2", "plasmid", "plasmid", "tsv:results/genomad/contig_classification.tsv:genome=EQ60_MAG40&contig=ctg8311:class", "str")
q("rep-hyd-genes", "genes in the [NiFe]-hydrogenase region of MR60-2 contig_3 (97.96-118.15 kb)", "sections/03_results.tex:231; sections/replicon-details.tex:2", "21", "", "json:results/replicon/replicon_regions.json:hydrogenase_region_cds", "round")
q("rep-cbb-genes", "genes in the CBB operon of MR60-2 contig_3 (89.05-97.82 kb)", "sections/03_results.tex:231", "8", "", "json:results/replicon/replicon_regions.json:cbb_region_cds", "round")
q("rep-super-kb", "CBB + hydrogenase supercluster span (kb)", "sections/03_results.tex:231; sections/replicon-details.tex:2", "29.1", "", "json:results/replicon/replicon_regions.json:supercluster_kb", "round")
# mobilome contrast
MS = "results/mobilome/stats_results.tsv"
q("mob-median59", "Site 59 median defence systems per genome", "sections/03_results.tex:198", "7.0", "7", f"tsv:{MS}:subset=all&metric=n_defense_systems:median59", "round")
q("mob-median60", "Site 60 median defence systems per genome", "sections/03_results.tex:198", "6.5", "6.5", f"tsv:{MS}:subset=all&metric=n_defense_systems:median60", "round")
q("mob-P-all", "Mann-Whitney P, defence systems, all genomes", "sections/03_results.tex:198", "0.011", "0.0109", f"tsv:{MS}:subset=all&metric=n_defense_systems:p_value", "round")
for sub, met, orig in (("isolates", "n_defense_systems", "0.2092"), ("isolates", "n_crispr_arrays", "0.42"), ("isolates", "n_spacers", "0.1747"),
                       ("iso_Gammaproteobacteria", "n_defense_systems", "0.3471"), ("iso_Gammaproteobacteria", "n_crispr_arrays", "0.007473"),
                       ("iso_Gammaproteobacteria", "n_spacers", "0.02537"), ("iso_Bacilli", "n_defense_systems", "0.06457"),
                       ("iso_Bacilli", "n_crispr_arrays", "0.201"), ("iso_Bacilli", "n_spacers", "0.2576")):
    q(f"mob-{sub}-{met}", f"Mann-Whitney P, {met}, {sub}: within the stated range 0.065-0.420 (sites similar)", "sections/03_results.tex:198",
      "0.065-0.420", orig, f"tsv:{MS}:subset={sub}&metric={met}:p_value", "gt:0.0645",
      "statement 'similar between sites (P=0.065-0.420)' tested as P >= 0.065")

# ---------------------------------------------------------------- inventory comparison (not re-run)
NR = "not re-run: inputs missing (see REPORT.md)"
for id_, quant, loc, man in (
    ("inv-perm59", "PERMANOVA R2 / P, ES-IC-EC Jaccard, Site 59", "sections/03_results.tex:54", "R2=0.393, P=0.0001"),
    ("inv-disp59", "PERMDISP P, Site 59", "sections/03_results.tex:54", "0.326"),
    ("inv-perm60", "PERMANOVA R2 / P, Site 60", "sections/03_results.tex:54", "R2=0.531, P=0.0032"),
    ("inv-disp60", "PERMDISP P, Site 60", "sections/03_results.tex:54", "0.744"),
    ("inv-ES", "ES genera (phyla) Site 59 / Site 60", "sections/03_results.tex:65 (Table 2)", "1,331 (42) / 512 (47)"),
    ("inv-IC", "IC genera (phyla) Site 59 / Site 60", "sections/03_results.tex:66 (Table 2); :54", "27 (4) / 22 (3)"),
    ("inv-EC", "EC Kraken2/Bracken genera (phyla) Site 59 / Site 60", "sections/03_results.tex:67 (Table 2); :54", "1,255 (36) / 841 (27)"),
    ("inv-shared", "genera shared ES and EC", "sections/03_results.tex:68 (Table 2)", "272 / 64"),
    ("inv-EConly", "EC genera absent from ES (fraction; ratio)", "sections/03_results.tex:69-71 (Table 2); :54", "983 (78.3%; 0.74) / 777 (92.4%; 1.52)"),
    ("inv-phyla", "EC-only genera of Methanobacteriota, Thermodesulfobacteriota, Halobacteriota, Mycoplasmatota", "sections/03_results.tex:72-75 (Table 2)", "32/5, 20/12, -/5, -/3"),
    ("inv-pseudo", "Pseudomonadota and Actinomycetota genera ES/EC", "sections/03_results.tex:76-77 (Table 2)", "344/642, 91/529; 13/102"),
    ("gcf-site", "GCFs restricted to one site", "sections/03_results.tex:132", "780 of 836 (93.3%)"),
    ("gcf-class", "GCFs restricted to one class / one genus", "sections/03_results.tex:132", "834 (99.8%) / 822 (98.3%)"),
):
    q(id_, quant, loc, man, "no original output in the package or on IBEX", "none", "none", NR)

with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(rows)
print(f"wrote {len(rows)} quantities to {OUT}")
