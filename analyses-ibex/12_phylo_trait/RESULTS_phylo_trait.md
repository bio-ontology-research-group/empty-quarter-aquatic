# Phylogeny-aware trait-environment test (Site 59 vs Site 60)

Question: do the site-discriminating functional traits reflect salinity/site
**selection**, or **lineage turnover** between the two water bodies? Site 59
(hypersaline pond, 131 genomes) and Site 60 (oasis, 80 genomes) share only a
small fraction of cultivable genera, so any per-site functional contrast is
confounded with wholesale lineage replacement. The test pairs an ordinary
logistic regression of each trait on site (ignores phylogeny) with a
phylogenetic logistic regression on the same contrast (accounts for shared
ancestry), plus the Fritz & Purvis D statistic for binary phylogenetic signal.

## Methods (provenance)

- **Phylogeny.** GTDB-Tk v2.5.2 (GTDB R226) `identify` + `align` on all 211
  genome assemblies produced the bac120 user MSA (all 211 retained); FastTree
  v2.1.11 (`-lg -gamma`) built the tree. For the comparative methods the tree
  was made binary (`multi2di`), zero-length terminal edges set to 1e-6, and
  midpoint-rooted; 173 of 211 bac120 sequences are unique (strain duplicates
  give zero-length tips).
- **Traits (12 binary markers).** From the metabolic-model crosswalk:
  `sox_inmodel` (Sox thiosulfate oxidation), `nif_flux_capable` (nitrogenase),
  `cbb_competent` (RuBisCO/CBB), `hyd_inmodel` ([NiFe]-hydrogenase). From
  KOfam hmmsearch against existing `all_hits.tsv` with the project KOfam
  thresholds: ectoine synthase ectC (K06720), kdpB salt-out K+ pump (K01547),
  dsrAB (K11180/K11181), taurine dioxygenase (K03119). New KOfam hmmsearch
  (DRAM KOfam profiles, project thresholds) added: umuC DNA pol V / translesion
  synthesis (K03502), conjugation/T4SS virB4|virD4 (K03199/K03205),
  denitrification nirK|nirS (K00368/K15864). Cysteate degradation from the
  fba_scav2 FBA flux call.
- **Stats.** R 4.5.0. `caper::phylo.d` (1000 permutations); `glm` binomial
  (Site 59 = reference; the "site" term is Site 60 vs Site 59); `glm` with class
  added as a non-phylogenetic robustness covariate; `phylolm::phyloglm`
  (`method='logistic_MPLE'`, penalized, robust to separation).

## Stats table

D interpretation: D~0 = Brownian/clustered, D~1 = phylogenetically random,
D>1 = overdispersed. `D_p_random` is P(no phylogenetic structure);
`D_p_brownian` is P(consistent with Brownian). All twelve traits reject
`D_p_random` = 0, so every trait is phylogenetically clustered.

| trait | S59 prev | S60 prev | D | D p_rand | D p_brown | glm coef | glm p | glm+class site p | phyloglm coef | phyloglm p | interpretation |
|---|---|---|---|---|---|---|---|---|---|---|---|
| umuC_tls (translesion synth.) | 0.244 | 0.000 | -0.255 | 0 | 0.945 | -18.44* | 0.988* | 0.994* | -3.220 | 0.184 | confined to S59 lineages (separation; phylogeny-confounded) |
| ectoine (ectC) | 0.473 | 0.225 | -0.029 | 0 | 0.621 | -1.130 | 4.1e-4 | 2.0e-5 | -0.001 | 0.995 | tracks lineage turnover |
| kdp_potassium (kdpB) | 0.053 | 0.400 | 0.132 | 0 | 0.175 | 2.469 | 4.3e-8 | 4.6e-8 | 0.187 | 0.550 | tracks lineage turnover |
| cysteate (FBA flux) | 0.290 | 0.075 | 0.191 | 0 | 0.076 | -1.617 | 5.2e-4 | 8.2e-3 | -0.000 | 1.000 | tracks lineage turnover |
| taurine_dox (K03119) | 0.031 | 0.037 | -0.038 | 0 | 0.561 | 0.213 | 0.784 | 0.854 | 0.000 | 1.000 | no site difference |
| dsrAB (K11180/81) | 0.000 | 0.013 | NA | NA | NA | NA | NA | NA | NA | NA | low power (1 genome) |
| sox_thiosulf | 0.466 | 0.412 | 0.141 | 0 | 0.103 | -0.216 | 0.451 | 0.059 | -0.063 | 0.784 | no site difference |
| nif_nitrogenase | 0.000 | 0.037 | -1.558 | 0 | 0.993 | 18.32* | 0.994* | 0.997* | -0.001 | 0.998 | S60-only, rare (separation) |
| rubisco_cbb | 0.000 | 0.075 | -0.571 | 0 | 0.913 | 19.05* | 0.994* | 0.996* | NA | NA | S60-only, rare (separation) |
| hyd_nife | 0.153 | 0.362 | 0.260 | 0 | 0.027 | 1.149 | 6.3e-4 | 0.575 | 0.165 | 0.513 | tracks lineage turnover |
| t4ss_conj (virB4/virD4) | 0.023 | 0.175 | 0.501 | 0 | 0.004 | 2.203 | 7.6e-4 | 0.159 | 1.398 | 0.013 | **site-associated beyond phylogeny** |
| nir_denit (nirK/nirS) | 0.260 | 0.200 | 0.280 | 0 | 0.014 | -0.338 | 0.325 | 0.154 | 0.114 | 0.695 | no site difference |

\* glm estimates marked with an asterisk come from complete or quasi-complete
separation (the trait is absent from one site), so the glm coefficient and p
value are not interpretable; the penalized phyloglm estimate is the reliable one.

### What the test shows

- Every trait carries significant phylogenetic signal (`D_p_random` = 0; most D
  between -0.26 and 0.50, at or below the Brownian expectation).
- Five traits that separate the two sites in raw prevalence lose the site effect
  under the phylogenetic model: ectoine (glm p = 4.1e-4 to phyloglm p = 0.995),
  kdp potassium (4.3e-8 to 0.550), cysteate (5.2e-4 to 1.000), and
  [NiFe]-hydrogenase (6.3e-4 to 0.513). The osmolyte, potassium, organosulfur,
  and hydrogen contrasts are explained by which lineages occupy each site.
- Translesion synthesis (umuC), nitrogenase, and RuBisCO are each confined to one
  site in raw counts, but each sits in a small set of clades (umuC D = -0.26;
  nif D = -1.56; rubisco D = -0.57), and none survives as an independent site
  effect; the raw site contrast is fully confounded with clade identity.
- One trait survives: conjugation/T4SS machinery (virB4/virD4) stays
  site-associated at Site 60 after the phylogenetic correction (phyloglm
  coef = 1.40, p = 0.013), and it is the least clustered of the discriminating
  traits (D = 0.50, `D_p_brownian` = 0.004 rejects Brownian toward overdispersion),
  the expected signature of a horizontally mobile function spread across lineages.
- Adjusting glm for class (7 classes) under-corrects: ectoine, kdp and cysteate
  stay significant at class level but collapse under the full tree, so
  phylogenetic resolution finer than class drives the confounding.

## Manuscript-ready paragraph (for section 3.5, house style)

Site 59 and Site 60 share few cultivable lineages, so a phylogenetic logistic
model separated salinity-linked selection from lineage turnover for twelve
functional markers. Each marker carried significant phylogenetic structure
(Fritz and Purvis D, permutation P < 0.001), with most D values at or below the
Brownian expectation. Markers that distinguished the two sites by raw prevalence
lost the association once shared ancestry entered the model. Ectoine synthase
shifted from a site coefficient of P = 0.0004 in ordinary regression to P = 0.995
under the phylogenetic model; the inducible kdp potassium pump moved from
P = 0.00000004 to P = 0.55, cysteate degradation from P = 0.0005 to P = 1.0, and
the [NiFe]-hydrogenase from P = 0.0006 to P = 0.51. Translesion synthesis,
nitrogenase, and RuBisCO each occurred at only one site but within a small number
of clades, and none held as an independent site effect. The osmotic, potassium,
organosulfur, hydrogen, DNA-damage, nitrogen-fixation, and carbon-fixation
contrasts between the two water bodies therefore reflect the replacement of whole
lineages rather than convergent selection within them. Conjugation and type IV
secretion machinery was the single exception: it remained enriched at the oasis
after phylogenetic correction (coefficient 1.40, P = 0.013) and showed the most
phylogenetically dispersed distribution of any marker (D = 0.50, departure from
Brownian P = 0.004), consistent with horizontal spread of mobile elements across
resident lineages at the sulfidic, lower-salinity site.

## Caveats

1. The design contrasts two water bodies, so "salinity" is a single binary axis
   confounded with every other geochemical and biological difference between the
   two sites. The test removes lineage turnover, not the other site-to-site
   differences. A continuous trait-environment model against the measured
   chemistry would be needed to attribute the surviving signal to salinity rather
   than to sulfide, gypsum, or nutrient differences.
2. The 87 MAGs are incomplete, so trait absences include false negatives;
   incompleteness is not random with respect to lineage and could deflate
   prevalence unevenly across clades. The conclusions rest on presence calls,
   which are more reliable than absence calls.
3. Trait calls come from three pipelines (metabolic-model flux for Sox, nif, CBB,
   hyd and cysteate; KOfam HMM presence for the remaining markers), so detection
   sensitivity is not uniform across traits.
4. Several markers are rare or site-exclusive (nitrogenase 3 genomes, RuBisCO 6,
   dsrAB 1, translesion synthesis absent at Site 60). Complete separation makes
   the ordinary regression coefficients uninterpretable for those traits; the
   penalized phyloglm estimate is reported instead, and RuBisCO would not
   converge even under penalization.
5. The tree is a single FastTree bac120 topology with no branch-support
   integration into the comparative models, and 38 of 211 tips are strain
   duplicates with zero-length terminal branches, which slightly inflates the
   effective phylogenetic clustering of common traits.
